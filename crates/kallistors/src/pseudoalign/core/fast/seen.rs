//! Results of reads and of list intersections that were found before.
//!
//! A third or more of the reads of an RNA-seq library repeat an earlier read
//! base for base: highly expressed transcripts have fewer positions than
//! reads. What a read contributes to a count depends on its bases only, so a
//! repeated read can take the answer of the first.
//!
//! The table keeps two reads per set, the last ones used, by 64 bits of a hash
//! that is independent of the set. Two different reads are taken for the same with a
//! probability of 2^-63 per lookup, which is below 10^-10 for a run of a
//! billion reads. The table is therefore only used on request.
//!
//! Reads that differ still meet the same pairs of transcript lists again and
//! again. A second table of the same kind gives the intersection of two lists
//! from their addresses, so that neither list has to be read.

use super::super::super::utils::{EcLists, SharedEcPool};
use super::super::super::{BorrowedReadEc, ReadEc};
use super::{OrientedRead, Sides};
use crate::util::memory::{Plain, zeroed};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// Sets of two reads, 32 bytes each.
const READ_SETS: usize = 1 << 22;
const PRODUCT_SETS: usize = 1 << 20;
/// Memory for EC lists that are not part of the index, over all workers.
const LIST_BYTES: usize = 64 << 20;

/// Twice `[tag ^ answer, answer]`. A reader that meets a half-written entry
/// sees a tag that does not match.
#[repr(C, align(32))]
struct Set([[AtomicU64; 2]; 2]);
// SAFETY: integers of equal size.
unsafe impl Plain for Set {}

/// Answers: a list's address with its length above, or one of these.
const ADDRESS_BITS: u32 = 48;
const UNMAPPED: u64 = 1;
const REJECTED: u64 = 2;
/// Lists are aligned to four bytes, so the last bits of an address are free.
/// They hold the orientation of a read where `store_oriented` was used.
const SIDE_BITS: u64 = 3;
const FORWARD: u64 = 1;
const REVERSE: u64 = 2;

pub(crate) struct SeenReads {
    reads: Answers,
    products: Answers,
    lists: Arc<SharedEcPool>,
}

impl Default for SeenReads {
    fn default() -> Self {
        Self {
            reads: Answers(zeroed(READ_SETS)),
            products: Answers(zeroed(PRODUCT_SETS)),
            lists: Arc::default(),
        }
    }
}

const K: [u64; 6] = [
    0xa076_1d64_78bd_642f,
    0xe703_7ed1_a0b4_28db,
    0x8ebc_6af0_9c88_c6e3,
    0x5899_65cc_7537_4cc3,
    0x1d8e_4e27_c47d_124f,
    0xeb44_acca_b455_d165,
];

#[inline(always)]
fn fold(a: u64, b: u64) -> u64 {
    let product = u128::from(a) * u128::from(b);
    product as u64 ^ (product >> 64) as u64
}

#[derive(Clone, Copy, Default)]
pub(super) struct ReadKey {
    set: u64,
    tag: u64,
}

impl ReadKey {
    /// Key for the intersection of two lists that stay where they are.
    #[inline]
    fn of_lists(a: &[u32], b: &[u32]) -> Self {
        let place =
            |list: &[u32]| list.as_ptr() as usize as u64 ^ (list.len() as u64) << ADDRESS_BITS;
        let (a, b) = (place(a), place(b));
        let (a, b) = (a.min(b), a.max(b));
        Self {
            set: fold(a ^ K[0], b ^ K[1]),
            tag: fold(a ^ K[2], b ^ K[3]),
        }
    }

    /// `mate` separates reads whose answers depend on their place in the pair.
    #[inline]
    pub(super) fn new(read: &[u8], mate: usize) -> Self {
        let seed = (read.len() as u64) << 1 | mate as u64;
        let (mut set, mut tag) = (K[4] ^ seed, K[5] ^ seed);
        let mut add = |block: &[u8; 16]| {
            let value = u128::from_le_bytes(*block);
            let (low, high) = (value as u64, (value >> 64) as u64);
            set = fold(low ^ K[0] ^ set, high ^ K[1]);
            tag = fold(low ^ K[2], high ^ K[3] ^ tag);
        };
        let (blocks, rest) = read.as_chunks::<16>();
        blocks.iter().for_each(&mut add);
        if !rest.is_empty() {
            // The last 16 bases, of which some were seen already.
            match read.last_chunk() {
                Some(last) => add(last),
                None => {
                    let mut last = [0; 16];
                    last[..rest.len()].copy_from_slice(rest);
                    add(&last);
                }
            }
        }
        Self {
            set: fold(set ^ K[1], K[2]),
            tag: fold(tag ^ K[3], K[0]),
        }
    }
}

/// Fixed table from keys to answers.
struct Answers(Vec<Set>);

impl Answers {
    #[inline]
    fn set(&self, key: ReadKey) -> &Set {
        &self.0[key.set as usize & (self.0.len() - 1)]
    }

    #[inline]
    fn answer(&self, key: ReadKey) -> Option<u64> {
        let read = |[check, answer]: &[AtomicU64; 2]| {
            // Acquire: a list is complete before its address is stored.
            let answer = answer.load(Ordering::Acquire);
            (answer != 0 && check.load(Ordering::Relaxed) ^ answer == key.tag).then_some(answer)
        };
        let [last, before] = &self.set(key).0;
        read(last).or_else(|| {
            let answer = read(before)?;
            self.put(key, answer);
            Some(answer)
        })
    }

    /// Make this the last read of its set. Racing writers can lose a read or
    /// keep one twice, which costs a later hit at most.
    #[inline]
    fn put(&self, key: ReadKey, answer: u64) {
        let [last, before] = &self.set(key).0;
        for (old, new) in last.iter().zip(before) {
            new.store(old.load(Ordering::Acquire), Ordering::Release);
        }
        last[0].store(key.tag ^ answer, Ordering::Relaxed);
        last[1].store(answer, Ordering::Release);
    }
}

impl SeenReads {
    #[inline]
    pub(super) fn prefetch(&self, key: ReadKey) {
        crate::util::prefetch(self.reads.set(key));
    }

    /// Whether the read is known; asks for its list if it has one.
    #[inline]
    pub(super) fn peek(&self, key: ReadKey) -> bool {
        self.reads.answer(key).is_some_and(|answer| {
            if let Some(first) = Self::list(answer).first() {
                crate::util::prefetch(first);
            }
            true
        })
    }

    /// The list of an answer, empty for the answers without one.
    #[inline]
    fn list<'a>(answer: u64) -> &'a [u32] {
        let len = (answer >> ADDRESS_BITS) as usize;
        if len == 0 {
            return &[];
        }
        let start = (answer & ((1 << ADDRESS_BITS) - 1) & !SIDE_BITS) as usize as *const u32;
        // SAFETY: `store` took the address from a list of `len` transcripts
        // in the index or in `lists`. Both outlive the mapping run, and a
        // table serves a single run.
        unsafe { std::slice::from_raw_parts(start, len) }
    }

    /// The earlier answer for this read, `None` if it is not known.
    #[inline]
    #[allow(clippy::option_option)]
    pub(super) fn get<'index>(&self, key: ReadKey) -> Option<Option<BorrowedReadEc<'index>>> {
        let answer = self.reads.answer(key)?;
        if answer == UNMAPPED {
            return Some(None);
        }
        Some(Some(BorrowedReadEc {
            read: ReadEc {
                hard_reject_pair: answer == REJECTED,
                ..ReadEc::unplaced(Vec::new())
            },
            borrowed: Some(Self::list(answer)),
        }))
    }

    /// The transcripts an earlier single read was counted for.
    #[inline]
    pub(super) fn get_list(&self, key: ReadKey) -> Option<&[u32]> {
        self.reads.answer(key).map(Self::list)
    }

    /// Remember the answer of a mapped read. `permanent` lists are part of the
    /// index or came from here; others are copied. Returns the permanent list.
    pub(super) fn store<'index>(
        &self,
        key: ReadKey,
        ec: &[u32],
        permanent: Option<&'index [u32]>,
        rejected: bool,
        lists: &mut EcLists,
    ) -> Option<&'index [u32]> {
        if rejected || ec.is_empty() {
            // An empty list and no hit at all count the same.
            self.reads
                .put(key, if rejected { REJECTED } else { UNMAPPED });
            return None;
        }
        let list = permanent.or_else(|| lists.keep(ec))?;
        if let Some(answer) = Self::encode(list) {
            self.reads.put(key, answer);
        }
        Some(list)
    }

    /// `get` for a read that `store_oriented` stored. A read with parts for
    /// both orientations counts as unknown.
    #[inline]
    #[allow(clippy::option_option)]
    pub(super) fn get_oriented<'index>(
        &self,
        key: ReadKey,
    ) -> Option<Option<OrientedRead<'index>>> {
        let answer = self.reads.answer(key)?;
        if answer == UNMAPPED {
            return Some(None);
        }
        let sides = if answer != REJECTED && answer & SIDE_BITS == REVERSE {
            Sides::Reverse
        } else if answer == REJECTED || answer & SIDE_BITS == FORWARD {
            Sides::Forward
        } else {
            return None;
        };
        let read = BorrowedReadEc {
            read: ReadEc {
                hard_reject_pair: answer == REJECTED,
                ..ReadEc::unplaced(Vec::new())
            },
            borrowed: Some(Self::list(answer)),
        };
        Some(Some(OrientedRead { read, sides }))
    }

    /// Remember a mapped read with its orientation, and refer to the
    /// permanent copy of its class.
    pub(super) fn store_oriented(
        &self,
        key: ReadKey,
        read: Option<&mut OrientedRead<'_>>,
        lists: &mut EcLists,
    ) {
        let Some(OrientedRead { read, sides }) = read else {
            return self.reads.put(key, UNMAPPED);
        };
        if read.rejected() || read.ec().is_empty() {
            let answer = if read.rejected() { REJECTED } else { UNMAPPED };
            return self.reads.put(key, answer);
        }
        if read.borrowed.is_none() {
            read.borrowed = lists.keep(&read.read.ec);
        }
        let side = match sides {
            Sides::Forward => FORWARD,
            Sides::Reverse => REVERSE,
            // Mapped again when it comes back.
            Sides::Parts(_) => return,
        };
        if let Some(answer) = read.borrowed.and_then(Self::encode) {
            self.reads.put(key, answer | side);
        }
    }

    #[inline]
    fn encode(list: &[u32]) -> Option<u64> {
        if list.is_empty() {
            return Some(UNMAPPED);
        }
        let address = list.as_ptr() as usize as u64;
        (address >> ADDRESS_BITS == 0 && list.len() < 1 << (64 - ADDRESS_BITS))
            .then_some(address | (list.len() as u64) << ADDRESS_BITS)
    }

    /// The lists one of `workers` adds to this table.
    pub(super) fn lists(&self, workers: usize) -> EcLists {
        EcLists::new(Arc::clone(&self.lists), LIST_BYTES / workers.max(1))
    }
}

/// A worker's access to the tables of a run.
pub(crate) struct Reuse {
    pub(super) table: Arc<SeenReads>,
    pub(super) lists: EcLists,
    /// Pairs of lists whose intersection was requested, oldest at `next`.
    waiting: [Option<Waiting>; WAITING],
    next: usize,
}
/// Lists as answers.
#[derive(Clone, Copy)]
struct Waiting {
    key: ReadKey,
    a: u64,
    b: u64,
}
const WAITING: usize = 4;

impl Reuse {
    pub(super) fn new(table: Arc<SeenReads>, workers: usize) -> Self {
        let lists = table.lists(workers);
        Self {
            table,
            lists,
            waiting: [None; WAITING],
            next: 0,
        }
    }

    /// Request the intersection of two permanent lists and return an earlier
    /// one, as `intersect` does, if there is one.
    #[inline]
    #[allow(clippy::option_option)]
    pub(crate) fn intersect_later<'index>(
        &mut self,
        a: &'index [u32],
        b: &'index [u32],
        computed: &mut Vec<u32>,
    ) -> Option<Option<&'index [u32]>> {
        let (Some(first), Some(second)) = (SeenReads::encode(a), SeenReads::encode(b)) else {
            return Some(self.intersect(a, b, computed));
        };
        let key = ReadKey::of_lists(a, b);
        crate::util::prefetch(self.table.products.set(key));
        let request = Waiting {
            key,
            a: first,
            b: second,
        };
        self.exchange(Some(request), computed)
    }

    /// The next requested intersection when no more are requested.
    #[allow(clippy::option_option)]
    pub(crate) fn intersect_last<'index>(
        &mut self,
        computed: &mut Vec<u32>,
    ) -> Option<Option<&'index [u32]>> {
        (0..WAITING).find_map(|_| self.exchange(None, computed))
    }

    #[inline]
    #[allow(clippy::option_option)]
    fn exchange<'index>(
        &mut self,
        request: Option<Waiting>,
        computed: &mut Vec<u32>,
    ) -> Option<Option<&'index [u32]>> {
        let waiting = std::mem::replace(&mut self.waiting[self.next], request);
        self.next = (self.next + 1) % WAITING;
        let Waiting { key, a, b } = waiting?;
        if let Some(answer) = self.table.products.answer(key) {
            return Some(Some(SeenReads::list(answer)));
        }
        Some(self.compute(key, SeenReads::list(a), SeenReads::list(b), computed))
    }

    /// The intersection of two permanent lists, as a permanent list. `None`
    /// if there is no room for it; then it is in `computed`.
    #[inline]
    pub(crate) fn intersect<'index>(
        &mut self,
        a: &'index [u32],
        b: &'index [u32],
        computed: &mut Vec<u32>,
    ) -> Option<&'index [u32]> {
        if std::ptr::eq(a, b) {
            return Some(a);
        }
        self.requested(ReadKey::of_lists(a, b), a, b, computed)
    }

    /// Ask for the answer of `intersect`, which `requested` then returns.
    #[inline]
    pub(super) fn request(&self, a: &[u32], b: &[u32]) -> ReadKey {
        let key = ReadKey::of_lists(a, b);
        crate::util::prefetch(self.table.products.set(key));
        key
    }

    #[inline]
    pub(super) fn requested<'index>(
        &mut self,
        key: ReadKey,
        a: &'index [u32],
        b: &'index [u32],
        computed: &mut Vec<u32>,
    ) -> Option<&'index [u32]> {
        if let Some(answer) = self.table.products.answer(key) {
            return Some(SeenReads::list(answer));
        }
        self.compute(key, a, b, computed)
    }

    #[inline(never)]
    fn compute<'index>(
        &mut self,
        key: ReadKey,
        a: &'index [u32],
        b: &'index [u32],
        computed: &mut Vec<u32>,
    ) -> Option<&'index [u32]> {
        super::intersect_sorted(a, b, computed);
        let list = if computed.is_empty() {
            &[]
        } else if computed == a {
            a
        } else if computed == b {
            b
        } else {
            self.lists.keep(computed)?
        };
        if let Some(answer) = SeenReads::encode(list) {
            self.table.products.put(key, answer);
        }
        Some(list)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn keys_depend_on_every_base_the_length_and_the_mate() {
        let read: Vec<u8> = (0..160).map(|i| b"ACGT"[i * i % 7 % 4]).collect();
        let (mut sets, mut tags, mut keys) = (HashSet::new(), HashSet::new(), 0);
        for len in 1..=read.len() {
            for mate in 0..2 {
                let mut read = read[..len].to_vec();
                let mut add = |read: &[u8]| {
                    let key = ReadKey::new(read, mate);
                    sets.insert(key.set);
                    tags.insert(key.tag);
                    keys += 1;
                };
                add(&read);
                for at in 0..len {
                    let base = read[at];
                    read[at] = if base == b'A' { b'C' } else { b'A' };
                    add(&read);
                    read[at] = base;
                }
            }
        }
        assert_eq!((sets.len(), tags.len()), (keys, keys));
    }

    #[test]
    fn answers_come_back_unless_the_set_was_taken() {
        let seen = SeenReads::default();
        let mut lists = seen.lists(1);
        let key = |i: usize| ReadKey::new(format!("read {i}").as_bytes(), 0);
        let index: Vec<u32> = (0..100).collect();
        for i in 0..1000 {
            let own: Vec<u32> = (i as u32..i as u32 + 3).collect();
            let _ = match i % 4 {
                0 => {
                    let list = &index[..1 + i % 50];
                    seen.store(key(i), list, Some(list), false, &mut lists)
                }
                1 => seen.store(key(i), &own, None, false, &mut lists),
                2 => seen.store(key(i), &own, None, true, &mut lists),
                _ => seen.store(key(i), &[], None, false, &mut lists),
            };
        }
        let mut known = 0;
        for i in 0..1000 {
            let Some(answer) = seen.get(key(i)) else {
                continue;
            };
            known += 1;
            match (i % 4, answer) {
                (0, Some(read)) => assert_eq!(read.ec(), &index[..1 + i % 50]),
                (1, Some(read)) => {
                    assert_eq!(read.ec(), [i as u32, i as u32 + 1, i as u32 + 2]);
                }
                (2, Some(read)) => assert!(read.read.hard_reject_pair),
                (3, None) => {}
                _ => panic!("wrong answer for {i}"),
            }
        }
        assert!(known > 990);
        assert!(seen.get(key(1000)).is_none());
        // Without room, only lists that are stored already can be kept.
        let mut full = EcLists::new(Arc::clone(&seen.lists), 0);
        assert!(full.keep(&[5, 6, 7]).is_none());
    }

    #[test]
    fn products_equal_plain_intersections_and_stay_valid() {
        let table = Arc::new(SeenReads::default());
        let mut reuse = Reuse::new(Arc::clone(&table), 1);
        let mut crowded = Reuse::new(table, 1);
        crowded.lists = EcLists::new(Arc::default(), 0);
        let mut state = 3u64;
        let lists: Vec<Vec<u32>> = (0..60)
            .map(|i| {
                (0..200u32)
                    .filter(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        (state >> 40) % 60 < i
                    })
                    .collect()
            })
            .collect();
        let mut out = Vec::new();
        let mut waiting = std::collections::VecDeque::new();
        for _ in 0..3 {
            for a in &lists {
                for b in &lists {
                    let expected: Vec<u32> = a.iter().copied().filter(|x| b.contains(x)).collect();
                    assert_eq!(reuse.intersect(a, b, &mut out).unwrap(), expected);
                    let later = reuse.intersect_later(a, b, &mut out);
                    waiting.push_back(expected.clone());
                    if let Some(found) = later {
                        assert_eq!(found.unwrap(), waiting.pop_front().unwrap());
                    }
                    let found = crowded.intersect(b, a, &mut out);
                    assert_eq!(found.unwrap_or(&out), expected);
                }
            }
        }
        while let Some(found) = reuse.intersect_last(&mut out) {
            assert_eq!(found.unwrap(), waiting.pop_front().unwrap());
        }
        assert!(waiting.is_empty());
    }
}
