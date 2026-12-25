use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::ptr::NonNull;
use std::sync::{Arc, Mutex};

use crate::bias::BiasCounts;

use super::EcCounts;

// EC keys contain internally generated numeric transcript IDs. Complete vector
// checks below establish identity, including when fingerprints collide.
#[derive(Default)]
pub(crate) struct EcKeyHasher(u64);

impl EcKeyHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.0 = (self.0.rotate_left(5) ^ word).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl Hasher for EcKeyHasher {
    #[inline]
    fn finish(&self) -> u64 {
        let hash = (self.0 ^ (self.0 >> 33)).wrapping_mul(0xff51_afd7_ed55_8ccd);
        hash ^ (hash >> 33)
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (chunks, rest) = bytes.as_chunks::<8>();
        for &chunk in chunks {
            self.add(u64::from_ne_bytes(chunk));
        }
        if !rest.is_empty() {
            let mut word = [0; 8];
            word[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_ne_bytes(word));
        }
    }

    #[inline]
    fn write_usize(&mut self, value: usize) {
        self.add(value as u64);
    }
}

#[derive(Default)]
struct EcFingerprintHasher(u64);
impl Hasher for EcFingerprintHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.0 = self.0.rotate_left(8) ^ u64::from(byte);
        }
    }
    fn write_u64(&mut self, value: u64) {
        self.0 = value;
    }
    fn write_u32(&mut self, value: u32) {
        // Mix into both halves so SwissTable's high-bit control tags retain entropy.
        self.0 = u64::from(value).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    }
}

/// One distinct EC in a pool: `[id, previous, length, transcripts...]`.
/// Distinct ECs with the same fingerprint are linked through `previous`; the
/// hash alone is never an EC identity.
#[derive(Clone, Copy)]
struct SharedEcKey(NonNull<u32>);
const KEY_HEADER: usize = 3;
const NO_KEY: u32 = u32::MAX;

// SAFETY: a key is written before it is published and never changes again.
unsafe impl Send for SharedEcKey {}

impl SharedEcKey {
    /// # Safety
    /// The pool that made this key must outlive the returned slice.
    #[inline]
    unsafe fn ec<'pool>(self) -> &'pool [u32] {
        // SAFETY: `intern` initialized the header and `length` transcripts.
        unsafe {
            let length = self.0.add(2).read() as usize;
            std::slice::from_raw_parts(self.0.add(KEY_HEADER).as_ptr(), length)
        }
    }
    #[inline]
    fn prefetch(&self) {
        // SAFETY: only the address is used, and a pool outlives its workers.
        crate::util::prefetch(unsafe { self.0.as_ref() });
    }
    /// # Safety
    /// The pool that made this key must still exist.
    #[inline]
    unsafe fn header(self, field: usize) -> u32 {
        // SAFETY: `field < KEY_HEADER`, which `intern` initialized.
        unsafe { self.0.add(field).read() }
    }
}

#[derive(Default)]
struct SharedShard {
    heads: HashMap<u64, u32, BuildHasherDefault<EcFingerprintHasher>>,
    keys: Vec<SharedEcKey>,
    /// Append-only storage of the keys. Full blocks are kept, never moved.
    blocks: Vec<Vec<u32>>,
}

impl SharedShard {
    fn intern(&mut self, shard: usize, hash: u64, ec: &[u32]) -> SharedEcKey {
        let head = self.heads.get(&hash).copied().unwrap_or(NO_KEY);
        let mut at = head;
        while at != NO_KEY {
            let key = self.keys[at as usize];
            // SAFETY: `self.blocks` holds the key.
            unsafe {
                if key.ec() == ec {
                    return key;
                }
                at = key.header(1);
            }
        }
        let words = KEY_HEADER + ec.len();
        if self
            .blocks
            .last()
            .is_none_or(|b| b.capacity() - b.len() < words)
        {
            let size = 1024usize << self.blocks.len().min(6);
            self.blocks.push(Vec::with_capacity(size.max(words)));
        }
        let block = self.blocks.last_mut().expect("a block with room");
        let start = block.len();
        let local = self.keys.len();
        let id = local * SHARDS + shard;
        assert!(id < NO_KEY as usize, "too many distinct ECs");
        block.extend_from_slice(&[id as u32, head, ec.len() as u32]);
        block.extend_from_slice(ec);
        // The block had room, so its storage did not move. Derive the pointer
        // from the whole block, so that it may read the complete key.
        // SAFETY: `start` is inside the block.
        let key = SharedEcKey(unsafe { NonNull::new_unchecked(block.as_mut_ptr().add(start)) });
        self.keys.push(key);
        self.heads.insert(hash, local as u32);
        key
    }
}

const SHARDS: usize = 64;

/// All distinct ECs of one mapping run, stored once and numbered, so that
/// workers can be merged by number.
pub(crate) struct SharedEcPool {
    shards: [Mutex<SharedShard>; SHARDS],
}
impl Default for SharedEcPool {
    fn default() -> Self {
        Self {
            shards: std::array::from_fn(|_| Mutex::default()),
        }
    }
}
impl SharedEcPool {
    fn intern(&self, hash: u64, ec: &[u32]) -> SharedEcKey {
        let shard = (hash >> 58) as usize;
        self.shards[shard]
            .lock()
            .expect("EC pool poisoned")
            .intern(shard, hash, ec)
    }

    /// Every EC once, with the summed counts of all workers.
    pub(crate) fn merge(
        &self,
        workers: &[(Vec<u32>, Vec<u32>)],
        threads: usize,
    ) -> (Vec<Vec<u32>>, Vec<u32>) {
        let (classes, [counts]) = self.merge_sets(&[workers], threads);
        (classes, counts)
    }

    /// Every EC once, with the summed counts of each set of workers.
    pub(crate) fn merge_sets<const SETS: usize>(
        &self,
        sets: &[impl AsRef<[(Vec<u32>, Vec<u32>)]>; SETS],
        threads: usize,
    ) -> (Vec<Vec<u32>>, [Vec<u32>; SETS]) {
        let mut base = Vec::with_capacity(SHARDS);
        let mut total = 0;
        for shard in &self.shards {
            base.push(total);
            total += shard.lock().expect("EC pool poisoned").keys.len();
        }
        let counts = std::array::from_fn(|set| {
            let mut counts = vec![0u32; total];
            for (ids, local) in sets[set].as_ref() {
                for (&id, &count) in ids.iter().zip(local) {
                    let slot = &mut counts[base[id as usize % SHARDS] + id as usize / SHARDS];
                    *slot = slot.saturating_add(count);
                }
            }
            counts
        });
        let next = std::sync::atomic::AtomicUsize::new(0);
        let copy = || {
            let mut out = Vec::new();
            loop {
                let shard = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(keys) = self.shards.get(shard) else {
                    return out;
                };
                let mut keys = keys.lock().expect("EC pool poisoned");
                // SAFETY: the shard's blocks are released only below.
                let list = |k: &SharedEcKey| super::packed::transcripts(unsafe { k.ec() });
                let ecs: Vec<Vec<u32>> = keys.keys.iter().map(list).collect();
                *keys = SharedShard::default();
                out.push((shard, ecs));
            }
        };
        let mut parts: Vec<(usize, Vec<Vec<u32>>)> = std::thread::scope(|scope| {
            let handles: Vec<_> = (1..threads.min(SHARDS))
                .map(|_| scope.spawn(copy))
                .collect();
            let mut parts = copy();
            for handle in handles {
                parts.extend(handle.join().expect("EC merge worker panicked"));
            }
            parts
        });
        parts.sort_unstable_by_key(|part| part.0);
        let mut classes = Vec::with_capacity(total);
        for (_, mut part) in parts {
            classes.append(&mut part);
        }
        (classes, counts)
    }
}

/// Counts of one worker, by the pool's keys.
///
/// Finding an EC reads its table slot, then its key, and both usually come
/// from memory. ECs wait in a short queue so that several of these loads
/// overlap: the slot is requested on entry, the key half a queue later, and
/// the count is made when the place is needed again.
struct SharedWorker {
    /// Keeps the keys in `slots` readable.
    pool: Arc<SharedEcPool>,
    /// Open addressing with linear probing; at most three quarters full.
    slots: Vec<CountSlot>,
    /// Pool numbers and counts, by the numbers in `slots`.
    ids: Vec<u32>,
    counts: Vec<u32>,
    queue: [(u64, Vec<u32>); QUEUE],
    at: usize,
    /// Counts of the lists that keep their address, found by it. Open
    /// addressing as in `slots`.
    permanent: Vec<PermanentSlot>,
    /// How many of these are used.
    permanent_len: usize,
    /// Permanent lists to be counted.
    waiting: [(*const u32, u32); QUEUE],
    waiting_at: usize,
}
const QUEUE: usize = 8;

/// `start` is null in a free slot.
#[derive(Clone, Copy)]
struct PermanentSlot {
    start: *const u32,
    len: u32,
    count: u32,
}
const FREE_SLOT: PermanentSlot = PermanentSlot {
    start: std::ptr::null(),
    len: 0,
    count: 0,
};

#[derive(Clone, Copy)]
struct CountSlot {
    key: Option<SharedEcKey>,
    /// Part of the hash, compared before the key is read.
    tag: u32,
    id: u32,
}

impl SharedWorker {
    const FREE: CountSlot = CountSlot {
        key: None,
        tag: 0,
        id: 0,
    };

    fn new(pool: Arc<SharedEcPool>) -> Self {
        Self {
            pool,
            slots: vec![Self::FREE; 1 << 12],
            ids: Vec::new(),
            counts: Vec::new(),
            queue: Default::default(),
            at: 0,
            permanent: Vec::new(),
            permanent_len: 0,
            waiting: [(std::ptr::null(), 0); QUEUE],
            waiting_at: 0,
        }
    }

    #[inline]
    fn start(&self, hash: u64) -> usize {
        hash as usize & (self.slots.len() - 1)
    }

    fn add(&mut self, ec: &[u32]) {
        debug_assert!(!ec.is_empty());
        self.settle(self.at);
        let hash = EcCountMap::fingerprint(ec);
        crate::util::prefetch(&self.slots[self.start(hash)]);
        let (place, list) = &mut self.queue[self.at];
        *place = hash;
        list.extend_from_slice(ec);
        self.at = (self.at + 1) % QUEUE;
        // The entry half a queue away has its slot by now.
        let (hash, list) = &self.queue[(self.at + QUEUE / 2 - 1) % QUEUE];
        let slot = &self.slots[self.start(*hash)];
        if !list.is_empty()
            && let Some(key) = &slot.key
        {
            key.prefetch();
        }
    }

    /// Count an EC whose list keeps its address. Equal lists elsewhere are
    /// counted apart until `finish`.
    ///
    /// # Safety
    /// The list must exist until `finish`.
    unsafe fn add_permanent(&mut self, ec: &[u32]) {
        if self.permanent.is_empty() {
            self.permanent = vec![FREE_SLOT; 1 << 12];
        }
        self.settle_permanent(self.waiting_at);
        crate::util::prefetch(&self.permanent[self.permanent_start(ec.as_ptr())]);
        self.waiting[self.waiting_at] = (ec.as_ptr(), ec.len() as u32);
        self.waiting_at = (self.waiting_at + 1) % QUEUE;
    }

    #[inline]
    fn permanent_start(&self, list: *const u32) -> usize {
        let mixed = (list as usize as u64 >> 2).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        (mixed >> 32) as usize & (self.permanent.len() - 1)
    }

    /// Slot of a list, or the free one where it belongs.
    #[inline]
    fn permanent_slot(&self, list: *const u32, len: u32) -> usize {
        let mut at = self.permanent_start(list);
        loop {
            let slot = &self.permanent[at];
            if slot.start.is_null() || (slot.start == list && slot.len == len) {
                return at;
            }
            at = (at + 1) & (self.permanent.len() - 1);
        }
    }

    fn settle_permanent(&mut self, place: usize) {
        let (start, len) = std::mem::replace(&mut self.waiting[place], (std::ptr::null(), 0));
        if start.is_null() {
            return;
        }
        let at = self.permanent_slot(start, len);
        let slot = &mut self.permanent[at];
        slot.count = slot.count.saturating_add(1);
        if slot.start.is_null() {
            (slot.start, slot.len) = (start, len);
            self.permanent_len += 1;
            if self.permanent_len > self.permanent.len() / 4 * 3 {
                let larger = vec![FREE_SLOT; self.permanent.len() * 2];
                for slot in std::mem::replace(&mut self.permanent, larger) {
                    if !slot.start.is_null() {
                        let at = self.permanent_slot(slot.start, slot.len);
                        self.permanent[at] = slot;
                    }
                }
            }
        }
    }

    /// Count the EC at this place of the queue, if there is one.
    fn settle(&mut self, at: usize) {
        let (hash, mut list) = std::mem::take(&mut self.queue[at]);
        if !list.is_empty() {
            self.count(hash, &list);
            list.clear();
        }
        self.queue[at].1 = list;
    }

    fn count(&mut self, hash: u64, ec: &[u32]) {
        let slot = self.locate(hash, ec, true).expect("interned EC");
        let count = &mut self.counts[slot.id as usize];
        *count = count.saturating_add(1);
    }

    /// The entry of an EC, which is made if it is new and `insert` is set.
    #[inline]
    fn locate(&mut self, hash: u64, ec: &[u32], insert: bool) -> Option<CountSlot> {
        let tag = (hash >> 32) as u32;
        let mut at = self.start(hash);
        while let Some(key) = self.slots[at].key {
            // SAFETY: `self.pool` made the key and is still alive.
            if self.slots[at].tag == tag && unsafe { key.ec() } == ec {
                return Some(self.slots[at]);
            }
            at = (at + 1) & (self.slots.len() - 1);
        }
        if !insert {
            return None;
        }
        let key = self.pool.intern(hash, ec);
        let slot = CountSlot {
            key: Some(key),
            tag,
            id: self.ids.len() as u32,
        };
        self.slots[at] = slot;
        // SAFETY: as above. The pool numbers ECs below `u32::MAX`.
        self.ids.push(unsafe { key.header(0) });
        self.counts.push(0);
        if self.ids.len() > self.slots.len() / 4 * 3 {
            self.grow();
        }
        Some(slot)
    }

    fn grow(&mut self) {
        let larger = vec![Self::FREE; self.slots.len() * 2];
        for slot in std::mem::replace(&mut self.slots, larger) {
            if let Some(key) = slot.key {
                // SAFETY: as above.
                let mut at = self.start(EcCountMap::fingerprint(unsafe { key.ec() }));
                while self.slots[at].key.is_some() {
                    at = (at + 1) & (self.slots.len() - 1);
                }
                self.slots[at] = slot;
            }
        }
    }

    fn finish(mut self) -> (Vec<u32>, Vec<u32>) {
        for at in 0..QUEUE {
            self.settle(at);
            self.settle_permanent(at);
        }
        for slot in self.permanent.iter().filter(|slot| !slot.start.is_null()) {
            // SAFETY: `add_permanent` took it from a list that still exists.
            let ec = unsafe { std::slice::from_raw_parts(slot.start, slot.len as usize) };
            let key = self.pool.intern(EcCountMap::fingerprint(ec), ec);
            // SAFETY: the pool made the key and numbers ECs below `u32::MAX`.
            self.ids.push(unsafe { key.header(0) });
            self.counts.push(slot.count);
        }
        (self.ids, self.counts)
    }
}

/// EC lists that outlive the read they were made for, each stored once.
pub(crate) struct EcLists {
    worker: SharedWorker,
    /// Transcripts that may still be added.
    room: usize,
}

impl EcLists {
    pub(crate) fn new(pool: Arc<SharedEcPool>, bytes: usize) -> Self {
        Self {
            worker: SharedWorker::new(pool),
            room: bytes / 4,
        }
    }

    /// The stored copy of a list, which lives as long as the pool. `None` when
    /// there is no room for a new one.
    pub(crate) fn keep<'pool>(&mut self, ec: &[u32]) -> Option<&'pool [u32]> {
        let known = self.worker.ids.len();
        let room = ec.len() + KEY_HEADER;
        let hash = EcCountMap::fingerprint(ec);
        let slot = self.worker.locate(hash, ec, room <= self.room)?;
        if self.worker.ids.len() != known {
            self.room -= room;
        }
        // SAFETY: the caller keeps the pool as long as it uses the list.
        slot.key.map(|key| unsafe { key.ec() })
    }
}

// The public EC list owns each key once. Fingerprints select candidates;
// complete transcript vectors establish identity, including hash collisions.
#[derive(Default)]
pub(crate) struct EcCountMap {
    entries: HashMap<u32, u32, BuildHasherDefault<EcFingerprintHasher>>,
    wide_heads: HashMap<u32, usize>,
    collisions: HashMap<usize, usize>,
    shared: Option<SharedWorker>,
}

impl EcCountMap {
    pub(crate) fn shared(pool: Arc<SharedEcPool>) -> Self {
        Self {
            shared: Some(SharedWorker::new(pool)),
            ..Self::default()
        }
    }
    /// Store a shared worker's counts and return the pool's number for each.
    pub(crate) fn finish_shared(self, target: &mut EcCounts) -> Vec<u32> {
        let (ids, counts) = self.shared.expect("shared worker EC map").finish();
        target.counts = counts;
        ids
    }
    fn folded(hash: u64) -> u32 {
        hash as u32 ^ (hash >> 32) as u32
    }
    fn head_id(raw: u32, hash: u32, wide: &HashMap<u32, usize>) -> usize {
        if raw == u32::MAX {
            wide[&hash]
        } else {
            raw as usize
        }
    }
    fn encode_head(id: usize, hash: u32, wide: &mut HashMap<u32, usize>) -> u32 {
        if id >= u32::MAX as usize {
            wide.insert(hash, id);
            u32::MAX
        } else {
            if !wide.is_empty() {
                wide.remove(&hash);
            }
            id as u32
        }
    }
    fn fingerprint(ec: &[u32]) -> u64 {
        let mut hash = EcKeyHasher::default();
        ec.hash(&mut hash);
        hash.finish()
    }
    // The caller appends the complete key when the returned `new` flag is true.
    // A single hash/table probe covers both the lookup and insertion paths.
    fn get_or_insert(&mut self, ec: &[u32], classes: &[Vec<u32>]) -> (usize, bool) {
        self.get_or_insert_hashed(Self::fingerprint(ec), ec, classes)
    }
    fn get_or_insert_hashed(
        &mut self,
        hash: u64,
        ec: &[u32],
        classes: &[Vec<u32>],
    ) -> (usize, bool) {
        let next = classes.len();
        let hash = Self::folded(hash);
        match self.entries.entry(hash) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(Self::encode_head(next, hash, &mut self.wide_heads));
            }
            std::collections::hash_map::Entry::Occupied(mut entry) => {
                let head = Self::head_id(*entry.get(), hash, &self.wide_heads);
                let mut id = head;
                loop {
                    if classes[id].as_slice() == ec {
                        return (id, false);
                    }
                    match self.collisions.get(&id) {
                        Some(&previous) => id = previous,
                        None => break,
                    }
                }
                self.collisions.insert(next, head);
                entry.insert(Self::encode_head(next, hash, &mut self.wide_heads));
            }
        }
        (next, true)
    }
    pub(crate) fn get(&self, ec: &[u32], classes: &[Vec<u32>]) -> Option<usize> {
        self.get_hashed(Self::fingerprint(ec), ec, classes)
    }
    fn get_hashed(&self, hash: u64, ec: &[u32], classes: &[Vec<u32>]) -> Option<usize> {
        let hash = Self::folded(hash);
        let mut id = Self::head_id(*self.entries.get(&hash)?, hash, &self.wide_heads);
        loop {
            if classes[id].as_slice() == ec {
                return Some(id);
            }
            id = *self.collisions.get(&id)?;
        }
    }
    pub(crate) fn insert(&mut self, ec: &[u32], id: usize) {
        self.insert_hashed(Self::fingerprint(ec), id);
    }
    fn insert_hashed(&mut self, hash: u64, id: usize) {
        let hash = Self::folded(hash);
        let previous = self
            .entries
            .get(&hash)
            .map(|&raw| Self::head_id(raw, hash, &self.wide_heads));
        let raw = Self::encode_head(id, hash, &mut self.wide_heads);
        self.entries.insert(hash, raw);
        if let Some(previous) = previous {
            self.collisions.insert(id, previous);
        }
    }
}

pub(crate) fn add_ec_count(target: &mut EcCounts, target_map: &mut EcCountMap, ec: Vec<u32>) {
    if target_map.shared.is_some() {
        return add_ec_count_slice(target, target_map, &ec, false);
    }
    let (ec_id, new) = target_map.get_or_insert(&ec, &target.ec_list);
    if new {
        target.ec_list.push(ec);
        target.counts.push(0);
    }
    target.counts[ec_id] = target.counts[ec_id].saturating_add(1);
}

// Reusable paired-EC scratch remains with the worker; only new keys are copied.
/// Count one read. A `permanent` list exists until the counts are merged.
pub(crate) fn add_ec_count_slice(
    target: &mut EcCounts,
    target_map: &mut EcCountMap,
    ec: &[u32],
    permanent: bool,
) {
    if let Some(worker) = target_map.shared.as_mut() {
        return if permanent {
            // SAFETY: the caller's promise.
            unsafe { worker.add_permanent(ec) }
        } else {
            worker.add(ec)
        };
    }
    let (ec_id, new) = target_map.get_or_insert(ec, &target.ec_list);
    if new {
        target.ec_list.push(ec.to_vec());
        target.counts.push(0);
    }
    target.counts[ec_id] = target.counts[ec_id].saturating_add(1);
}

pub(crate) fn merge_ec_counts(target: &mut EcCounts, target_map: &mut EcCountMap, other: EcCounts) {
    target.reads_processed = target.reads_processed.saturating_add(other.reads_processed);
    target.reads_aligned = target.reads_aligned.saturating_add(other.reads_aligned);
    for (idx, ec) in other.ec_list.into_iter().enumerate() {
        let count = other.counts.get(idx).copied().unwrap_or(0);
        let (id, new) = target_map.get_or_insert(&ec, &target.ec_list);
        if new {
            target.ec_list.push(ec);
            target.counts.push(count);
        } else if let Some(slot) = target.counts.get_mut(id) {
            *slot = slot.saturating_add(count);
        }
    }

    match (&mut target.bias, other.bias) {
        (Some(target_bias), Some(other_bias)) => merge_bias_counts(target_bias, &other_bias),
        (None, Some(other_bias)) => {
            let mut bias = BiasCounts::new();
            merge_bias_counts(&mut bias, &other_bias);
            target.bias = Some(bias);
        }
        _ => {}
    }
    match (
        &mut target.fragment_length_stats,
        other.fragment_length_stats,
    ) {
        (Some(target_stats), Some(other_stats)) => target_stats.merge(&other_stats),
        (None, Some(other_stats)) => target.fragment_length_stats = Some(other_stats),
        _ => {}
    }
    match (&mut target.fragment_length_hist, other.fragment_length_hist) {
        (Some(target_hist), Some(other_hist)) => merge_fragment_hist(target_hist, &other_hist),
        (None, Some(other_hist)) => target.fragment_length_hist = Some(other_hist),
        _ => {}
    }
}

/// Combine the workers of one run, whose ECs are numbered by `pool`.
pub(crate) fn merge_shared_ec_counts(
    target: &mut EcCounts,
    workers: Vec<(EcCounts, Vec<u32>)>,
    pool: &SharedEcPool,
    threads: usize,
) {
    let mut lists = Vec::with_capacity(workers.len());
    for (mut counts, ids) in workers {
        debug_assert!(counts.ec_list.is_empty());
        lists.push((ids, std::mem::take(&mut counts.counts)));
        merge_ec_counts(target, &mut EcCountMap::default(), counts);
    }
    (target.ec_list, target.counts) = pool.merge(&lists, threads);
}

/// Replace the packed lists that a serial run may have counted.
pub(crate) fn expand_lists(counts: &mut EcCounts) {
    for list in &mut counts.ec_list {
        if super::packed::is_packed(list) {
            *list = super::packed::transcripts(list);
        }
    }
}

fn merge_bias_counts(target: &mut BiasCounts, other: &BiasCounts) {
    let len = target.counts.len().min(other.counts.len());
    for i in 0..len {
        target.counts[i] = target.counts[i].saturating_add(other.counts[i]);
    }
    target.total = target.total.saturating_add(other.total);
}

fn merge_fragment_hist(target: &mut [u32], other: &[u32]) {
    let len = target.len().min(other.len());
    for i in 0..len {
        target[i] = target[i].saturating_add(other[i]);
    }
}

#[cfg(test)]
mod count_map_tests {
    use super::*;

    #[test]
    fn shared_workers_keep_complete_collision_keys_and_merge_counts() {
        let pool = Arc::new(SharedEcPool::default());
        // SAFETY: `pool` outlives every use of the keys.
        let key = |ec: &[u32]| unsafe {
            let key = pool.intern(123, ec);
            (key.header(0), key.ec::<'static>())
        };
        let first = key(&[1, 2]);
        let different = key(&[2, 1]);
        assert_ne!(first.0, different.0);
        assert_eq!(first, key(&[1, 2]));
        assert_eq!(different, key(&[2, 1]));
        // Later keys must not move earlier ones, however long they are.
        for length in [0, 1, 1000, 1022, 5000, 70_000, 3] {
            let long: Vec<u32> = (0..length).collect();
            assert_eq!(key(&long).1, long);
        }
        assert_eq!(first, key(&[1, 2]));
        assert_eq!(first.1, [1, 2]);

        let pool = Arc::new(SharedEcPool::default());
        let mut target = EcCounts::new(false);
        let mut workers = Vec::new();
        for _ in 0..3 {
            let mut worker = EcCounts::new(false);
            let mut worker_map = EcCountMap::shared(Arc::clone(&pool));
            for key in [&[1, 2][..], &[2, 1][..], &[1, 2][..], &[7]] {
                add_ec_count_slice(&mut worker, &mut worker_map, key, false);
            }
            assert!(worker.ec_list.is_empty());
            worker.reads_processed = 4;
            let ids = worker_map.finish_shared(&mut worker);
            workers.push((worker, ids));
        }
        merge_shared_ec_counts(&mut target, workers, &pool, 3);
        assert_eq!(target.ec_list.len(), 3);
        let mut map = EcCountMap::default();
        for (id, ec) in target.ec_list.iter().enumerate() {
            map.insert(ec, id);
        }
        assert_eq!(target.reads_processed, 12);
        for (key, count) in [(vec![1, 2], 6), (vec![2, 1], 3), (vec![7], 3)] {
            assert_eq!(
                target.counts[map.get(&key, &target.ec_list).unwrap()],
                count
            );
        }
    }

    #[test]
    fn numeric_map_keeps_complete_ec_keys_and_counts() {
        let mut fast = EcCountMap::default();
        let mut target = EcCounts::new(false);
        let mut standard = HashMap::new();
        for i in 0..20_000u32 {
            let key = vec![0, i % 193, (i * 17) % 197, (i * 31) % 199];
            add_ec_count_slice(&mut target, &mut fast, &key, false);
            *standard.entry(key).or_insert(0u32) += 1;
        }
        assert_eq!(target.ec_list.len(), standard.len());
        for (key, count) in standard {
            let id = fast.get(&key, &target.ec_list).unwrap();
            assert_eq!(target.counts[id], count);
        }
        let keys = vec![vec![], vec![0], vec![0, 0], vec![0, 0, 0]];
        let mut forced = EcCountMap::default();
        for id in 0..keys.len() {
            assert_eq!(
                forced.get_or_insert_hashed(123, &keys[id], &keys[..id]),
                (id, true)
            );
        }
        for (id, key) in keys.iter().enumerate() {
            assert_eq!(forced.get_or_insert_hashed(123, key, &keys), (id, false));
        }
        for (id, key) in keys.iter().enumerate() {
            assert_eq!(forced.get_hashed(123, key, &keys), Some(id));
        }
        assert_eq!(forced.get_hashed(123, &[1], &keys), None);
        assert_eq!(forced.get_hashed(124, &[0], &keys), None);
        // Distinct full fingerprints can fold to the same key; vectors still decide.
        assert_eq!(
            forced.get_or_insert_hashed(123u64 << 32, &keys[0], &keys),
            (0, false)
        );
        let mut wide = HashMap::new();
        for id in [0, (u32::MAX - 1) as usize, u32::MAX as usize, usize::MAX, 1] {
            let raw = EcCountMap::encode_head(id, 7, &mut wide);
            assert_eq!(EcCountMap::head_id(raw, 7, &wide), id);
        }
    }
}
