//! Build aligned minimizer descriptors while looking up bitmap-selected positions.
use super::{
    BitmapPositions, BooPhf, EncodedUnitigs, LOAD_BATCH_POSITIONS, LOAD_MIN_PAR_CHUNK, MinzOffsets,
    MinzPositionIndex, UnitigBlockState, advance_unitig_state,
};
use crate::index::bifrost::MphfBatchKeys;
use crate::pseudoalign::fingerprints::{self, DISABLED};
use crate::timing::{self, Stage};
use crate::util::memory::zeroed;
use crate::util::prefetch;
use rayon::prelude::*;
use rdst::RadixSort;
use std::sync::atomic::{AtomicU16, Ordering};

const ORD_BITS: u32 = 26;
const ORD_LIMIT: usize = 1 << ORD_BITS;
const ORD_MASK: u64 = (1 << ORD_BITS) - 1;
const UID_LIMIT: usize = (1 << 21) - 1;
const UID_MASK: u64 = UID_LIMIT as u64;
/// Without KM positions or special minimizers the KM bit (code bit 37) is
/// never set, so the wide layout spends it on a 22nd unitig-ID bit. The
/// all-ones ID still tags multi-position buckets.
const WIDE_UID_LIMIT: usize = (1 << 22) - 1;

#[inline(always)]
const fn uid_mask<const W: bool>() -> u64 {
    if W { WIDE_UID_LIMIT as u64 } else { UID_MASK }
}
#[inline(always)]
const fn multi_tag<const W: bool>() -> u64 {
    uid_mask::<W>() << 42
}
/// Whether this input can use the 22-bit unitig-ID layout.
fn wide_layout(ctx: &Context<'_>, km: &[BitmapPositions], special: usize) -> bool {
    special == 0
        && ctx.encoded.km_bases.metadata.is_empty()
        && km.iter().all(|bitmap| bitmap.len() == 0)
}
const LOCAL_BITS: u32 = 20;
const LOCAL_MASK: u64 = (1 << LOCAL_BITS) - 1;
const LOOKUP_KEY_MASK: u64 = (1 << 46) - 1;
/// MPHF probes per batch during one-pass ordinary lookup.
const ONE_PASS_LANES: usize = 16;

pub(super) struct Context<'a> {
    pub(super) encoded: &'a EncodedUnitigs,
    pub(super) mphf: &'a BooPhf,
    pub(super) pool: &'a rayon::ThreadPool,
    pub(super) buckets: usize,
    pub(super) k: usize,
}
pub(super) fn eligible(
    ctx: &Context<'_>,
    ordinary: &[BitmapPositions],
    km: &[BitmapPositions],
    special: usize,
) -> bool {
    usize::BITS == 64
        && ctx.pool.current_num_threads() > 1
        && ctx.k == 31
        && ctx.encoded.g == 23
        && ordinary.len() <= 1
        && km.len() <= 1
        && ctx.buckets < ORD_LIMIT
        && ctx.encoded.unitig_bases.metadata.len()
            < if wide_layout(ctx, km, special) {
                WIDE_UID_LIMIT
            } else {
                UID_LIMIT
            }
        && ctx.encoded.km_bases.metadata.len() < UID_LIMIT
        && (0..ctx.encoded.unitig_bases.metadata.len()).all(|i| {
            ctx.encoded
                .unitig_bases
                .len(i)
                .is_some_and(|n| n < (1 << 16))
        })
        && ordinary
            .iter()
            .chain(km)
            .map(BitmapPositions::len)
            .chain(std::iter::once(special))
            .try_fold(0usize, usize::checked_add)
            .is_some_and(|n| n < ORD_LIMIT)
}

// Packed only during parallel lookup, never in the runtime descriptor table.
// 46 key bits (bucket26/local20), position38 and fingerprint12 fit in 96 bits.
#[derive(Clone, Copy)]
#[repr(C, packed(4))]
struct LookupRecord {
    low: u64,
    high: u32,
}
const _: () = assert!(std::mem::size_of::<LookupRecord>() == 12);
impl LookupRecord {
    fn new(bucket: u32, local: u32, position: u64, fingerprint: u16) -> Self {
        debug_assert!(fingerprint <= DISABLED);
        let key = (u64::from(bucket) << LOCAL_BITS) | u64::from(local);
        Self {
            low: key | (position << 46),
            high: ((position >> 18) as u32) | (u32::from(fingerprint) << 20),
        }
    }
    fn key(self) -> u64 {
        self.low & LOOKUP_KEY_MASK
    }
    fn bucket(self) -> usize {
        (self.key() >> LOCAL_BITS) as usize
    }
    fn local(self) -> u32 {
        (self.key() & LOCAL_MASK) as u32
    }
    fn position(self) -> u64 {
        (self.low >> 46) | (u64::from(self.high & ((1 << 20) - 1)) << 18)
    }
    fn fingerprint(self) -> u16 {
        (self.high >> 20) as u16
    }
}
/// Records of one input chunk, grouped by the high bits of their bucket. Input
/// order is kept inside a group, so ordinals ascend.
struct Grouped {
    records: Vec<LookupRecord>,
    ends: Vec<u32>,
}
impl Grouped {
    /// Groups are at most this many, so that one group's states fit in L2.
    const GROUP_BITS: u32 = 10;

    /// Buckets per group, as a shift.
    fn shift(buckets: usize) -> u32 {
        (usize::BITS - buckets.saturating_sub(1).leading_zeros()).saturating_sub(Self::GROUP_BITS)
    }
    fn new(input: &[LookupRecord], shift: u32) -> Self {
        let group = |record: &LookupRecord| record.bucket() >> shift;
        let mut next = [0u32; (1 << Self::GROUP_BITS) + 1];
        for record in input {
            next[group(record) + 1] += 1;
        }
        for i in 1..next.len() {
            next[i] += next[i - 1];
        }
        let mut records = vec![LookupRecord { low: 0, high: 0 }; input.len()];
        for record in input {
            let at = &mut next[group(record)];
            records[*at as usize] = *record;
            *at += 1;
        }
        Self {
            records,
            ends: next[..1 << Self::GROUP_BITS].to_vec(),
        }
    }
    fn group(&self, group: usize) -> &[LookupRecord] {
        let start = group.checked_sub(1).map_or(0, |before| self.ends[before]);
        &self.records[start as usize..self.ends[group] as usize]
    }
}
#[derive(Clone, Copy)]
#[repr(C)]
struct Event {
    key: u64,
    position: u64,
}
impl Event {
    fn new(bucket: usize, ordinal: u32, position: u64) -> Self {
        Self {
            key: ((bucket as u64) << ORD_BITS) | u64::from(ordinal),
            position,
        }
    }
    fn bucket(self) -> usize {
        (self.key >> ORD_BITS) as usize
    }
}
impl rdst::RadixKey for Event {
    // Bucket26 + ordinal26 use52 bits; pad to seven complete radix bytes.
    const LEVELS: usize = 7;
    fn get_level(&self, level: usize) -> u8 {
        ((self.key << 4) >> (level * 8)) as u8
    }
}
fn position_code<const W: bool>(position: u64) -> Option<u64> {
    let uid = position >> 32;
    let rel = position & 0x7fff_ffff;
    if W {
        // No KM bit: positions with bit 31 set take the raw overflow path.
        let rel = position & 0xffff_ffff;
        (uid < uid_mask::<W>() && rel < (1 << 16)).then_some((uid << 16) | rel)
    } else {
        (uid < UID_MASK && rel < (1 << 16))
            .then_some((uid << 16) | rel | (((position >> 31) & 1) << 37))
    }
}
fn decode_position<const W: bool>(code: u64) -> u64 {
    if W {
        ((code >> 16 & uid_mask::<W>()) << 32) | (code & 0xffff)
    } else {
        ((code >> 16 & UID_MASK) << 32) | (code & 0xffff) | ((code >> 37 & 1) << 31)
    }
}

struct Builder<const W: bool> {
    states: Vec<u64>,
    events: Vec<Event>,
}
impl<const W: bool> Builder<W> {
    fn new(buckets: usize, input: usize) -> Self {
        Self {
            states: zeroed(buckets),
            events: Vec::with_capacity(input.saturating_sub(buckets).saturating_mul(2).min(input)),
        }
    }
    #[inline]
    fn record_code(&mut self, bucket: usize, code: u64, ordinal: u32) {
        record_code_state::<W>(
            &mut self.states[bucket],
            &mut self.events,
            bucket,
            code,
            ordinal,
        );
    }
    fn record_existing(&mut self, bucket: usize, old: u64, current: Event) {
        record_existing_state::<W>(
            &mut self.states[bucket],
            &mut self.events,
            bucket,
            old,
            current,
        );
    }
    fn record_raw(&mut self, bucket: usize, position: u64, ordinal: u32) {
        if let Some(code) = position_code::<W>(position) {
            self.record_code(bucket, code, ordinal);
            return;
        }
        let old = self.states[bucket];
        let current = Event::new(bucket, ordinal, position);
        if old == 0 {
            self.states[bucket] = multi_tag::<W>() | 1;
            self.events.push(current);
        } else {
            self.record_existing(bucket, old, current);
        }
    }
    fn finish(mut self, pool: &rayon::ThreadPool) -> MinzPositionIndex {
        if self.events.len() > 1 {
            pool.install(|| self.events.radix_sort_builder().with_parallel(true).sort());
        }
        pool.install(|| {
            self.states.par_iter_mut().for_each(|state| {
                if *state == 0 {
                    *state = 1 << 63;
                } else if *state & multi_tag::<W>() != multi_tag::<W>() {
                    *state = decode_position::<W>(*state >> ORD_BITS);
                }
            })
        });
        let mut at = 0;
        while at < self.events.len() {
            let bucket = self.events[at].bucket();
            let mut end = at + 1;
            while end < self.events.len() && self.events[end].bucket() == bucket {
                end += 1;
            }
            debug_assert_eq!(self.states[bucket] & ORD_MASK, (end - at) as u64);
            // One-pass loading has the same exact runtime descriptor flags.
            // Its total input is already bounded below2^26, so counts fit.
            let flags = self.events[at..end].iter().fold(0u64, |flags, event| {
                if event.position >> 32 == u32::MAX as u64 {
                    flags
                        | (1u64 << 61)
                        | if event.position & 0x8000_0000 != 0 {
                            1u64 << 62
                        } else {
                            0
                        }
                } else {
                    flags
                }
            });
            self.states[bucket] = (1 << 63) | (((end - at) as u64) << 32) | at as u64 | flags;
            at = end;
        }
        let values = self.events.iter().map(|event| event.position).collect();
        if timing::is_enabled() {
            eprintln!("[index-one-pass] overflow_positions={}", self.events.len());
        }
        crate::index::scratch_pages::retire(self.events);
        MinzPositionIndex {
            offsets: MinzOffsets::Compact(Vec::new()),
            values,
            inline: Some(self.states),
            inline_building: false,
        }
    }
}
#[inline]
fn record_code_state<const W: bool>(
    state: &mut u64,
    events: &mut Vec<Event>,
    bucket: usize,
    code: u64,
    ordinal: u32,
) {
    let old = *state;
    if old == 0 {
        *state = (code << ORD_BITS) | (u64::from(ordinal) + 1);
        return;
    }
    record_existing_state::<W>(
        state,
        events,
        bucket,
        old,
        Event::new(bucket, ordinal, decode_position::<W>(code)),
    );
}
fn record_existing_state<const W: bool>(
    state: &mut u64,
    events: &mut Vec<Event>,
    bucket: usize,
    old: u64,
    current: Event,
) {
    if old & multi_tag::<W>() == multi_tag::<W>() {
        *state = old + 1;
    } else {
        events.push(Event::new(
            bucket,
            ((old & ORD_MASK) - 1) as u32,
            decode_position::<W>(old >> ORD_BITS),
        ));
        *state = multi_tag::<W>() | 2;
    }
    events.push(current);
}

fn merge_ordinary_chunks<const W: bool>(
    pool: &rayon::ThreadPool,
    builder: &mut Builder<W>,
    fingerprints: &[AtomicU16],
    chunks: &[Grouped],
    base: u32,
) {
    let shift = Grouped::shift(builder.states.len());
    let events: Vec<Vec<Event>> = pool.install(|| {
        builder
            .states
            .par_chunks_mut(1 << shift)
            .enumerate()
            .with_min_len(8)
            .fold(Vec::new, |mut events, (group, states)| {
                let first = group << shift;
                for (i, chunk) in chunks.iter().enumerate() {
                    if let Some(ahead) = chunks.get(i + 1) {
                        for record in ahead.group(group) {
                            prefetch(&states[record.bucket() - first]);
                        }
                    }
                    for &record in chunk.group(group) {
                        let bucket = record.bucket();
                        fingerprints::observe_serial(&fingerprints[bucket], record.fingerprint());
                        record_code_state::<W>(
                            &mut states[bucket - first],
                            &mut events,
                            bucket,
                            record.position(),
                            base + record.local(),
                        );
                    }
                }
                events
            })
            .collect()
    });
    for mut shard in events {
        builder.events.append(&mut shard);
    }
}

fn ordinary_batch<const W: bool>(
    ctx: &Context<'_>,
    builder: &mut Builder<W>,
    fingerprints: &[AtomicU16],
    positions: &[u64],
    base: u32,
) {
    let chunk_len =
        (positions.len() / (ctx.pool.current_num_threads() * 4).max(1)).max(LOAD_MIN_PAR_CHUNK);
    let shift = Grouped::shift(ctx.buckets);
    let chunks: Vec<Grouped> = ctx.pool.install(|| {
        positions
            .par_chunks(chunk_len)
            .enumerate()
            .map(|(chunk, positions)| {
                let mut records = Vec::with_capacity(positions.len());
                // Batched MPHF probes keep several independent rank-word misses
                // in flight; results and record order match per-key lookup.
                let mut keys = MphfBatchKeys::<ONE_PASS_LANES>::new();
                for (group, positions) in positions.chunks(ONE_PASS_LANES).enumerate() {
                    keys.clear();
                    for (lane, &position) in positions.iter().enumerate() {
                        keys.set(
                            lane,
                            ctx.encoded.unitig_bases.minimizer_at(
                                (position >> 32) as usize,
                                position as u32 as usize,
                                23,
                            ),
                        );
                    }
                    let buckets = ctx.mphf.lookup_batch(&keys);
                    for (lane, (bucket, bytes)) in buckets.into_iter().zip(keys.iter()).enumerate()
                    {
                        if lane >= positions.len() {
                            break;
                        }
                        if let (Some(bucket), Some(bytes)) = (bucket, bytes) {
                            let position = positions[lane];
                            let code = ((position >> 32) << 16) | (position & 0xffff);
                            records.push(LookupRecord::new(
                                bucket as u32,
                                (chunk * chunk_len + group * ONE_PASS_LANES + lane) as u32,
                                code,
                                fingerprints::word_fingerprint(u64::from_le_bytes(bytes)),
                            ));
                        }
                    }
                }
                Grouped::new(&records, shift)
            })
            .collect()
    });
    merge_ordinary_chunks(ctx.pool, builder, fingerprints, &chunks, base);
}
fn km_batch<const W: bool>(
    ctx: &Context<'_>,
    builder: &mut Builder<W>,
    fingerprints: &[AtomicU16],
    positions: &[u32],
    base: u32,
) {
    // The wide layout is selected only without KM positions; KM codes need bit 37.
    debug_assert!(!W);
    let chunk_len =
        (positions.len() / (ctx.pool.current_num_threads() * 4).max(1)).max(LOAD_MIN_PAR_CHUNK);
    let shift = Grouped::shift(ctx.buckets);
    let chunks: Vec<Grouped> = ctx.pool.install(|| {
        positions
            .par_chunks(chunk_len)
            .enumerate()
            .map(|(chunk, positions)| {
                let mut records = Vec::with_capacity(positions.len());
                for (i, &position) in positions.iter().enumerate() {
                    let uid = position as usize / 9;
                    let rel = position as usize % 9;
                    if let Some(bytes) = ctx.encoded.km_bases.minimizer_at(uid, rel, 23)
                        && let Some(bucket) = ctx.mphf.lookup(&bytes)
                    {
                        // Eligibility bounds UID/position widths. The shared
                        // record retains the KM bit in its spare high padding.
                        let code = ((uid as u64) << 16) | (1 << 37) | rel as u64;
                        records.push(LookupRecord::new(
                            bucket as u32,
                            (chunk * chunk_len + i) as u32,
                            code,
                            DISABLED,
                        ));
                    }
                }
                Grouped::new(&records, shift)
            })
            .collect()
    });
    merge_ordinary_chunks(ctx.pool, builder, fingerprints, &chunks, base);
}
pub(super) fn build(
    ctx: Context<'_>,
    ordinary: Vec<BitmapPositions>,
    km: Vec<BitmapPositions>,
    specials: Vec<(u64, u64)>,
) -> (MinzPositionIndex, Vec<AtomicU16>) {
    debug_assert!(eligible(&ctx, &ordinary, &km, specials.len()));
    if wide_layout(&ctx, &km, specials.len()) {
        build_layout::<true>(ctx, ordinary, km, specials)
    } else {
        build_layout::<false>(ctx, ordinary, km, specials)
    }
}

fn build_layout<const W: bool>(
    ctx: Context<'_>,
    ordinary: Vec<BitmapPositions>,
    km: Vec<BitmapPositions>,
    specials: Vec<(u64, u64)>,
) -> (MinzPositionIndex, Vec<AtomicU16>) {
    let _count = timing::scoped(Stage::MinimizerCountPass);
    let input: usize = ordinary
        .iter()
        .chain(&km)
        .map(BitmapPositions::len)
        .sum::<usize>()
        + specials.len();
    let mut builder = Builder::<W>::new(ctx.buckets, input);
    let fingerprints: Vec<AtomicU16> = zeroed(ctx.buckets);
    // Walking the bitmap is serial, so do it one batch ahead of the lookups.
    let (filled, batches) = crossbeam_channel::bounded::<(Vec<u64>, u32)>(0);
    let (used, spare) = crossbeam_channel::unbounded::<Vec<u64>>();
    let mut ordinal = std::thread::scope(|scope| {
        let encoded = ctx.encoded;
        let walker = scope.spawn(move || {
            let mut ordinal = 0u32;
            let next = || {
                let mut batch = spare.try_recv().unwrap_or_default();
                batch.clear();
                batch.reserve(LOAD_BATCH_POSITIONS);
                batch
            };
            let mut batch = next();
            let mut base = 0;
            for bitmap in ordinary {
                if encoded.unitig_bases.metadata.is_empty() {
                    ordinal += bitmap.len() as u32;
                    bitmap.retire();
                    continue;
                }
                let mut state = UnitigBlockState {
                    unitig_id: 0,
                    total_unitig_len: 0,
                    current_unitig_len: encoded.unitig_minimizer_count(0) as u64,
                };
                for position in bitmap.iter() {
                    advance_unitig_state(&mut state, encoded, u64::from(position));
                    let rel = u64::from(position) - state.total_unitig_len;
                    if batch.is_empty() {
                        base = ordinal;
                    }
                    batch.push(((state.unitig_id as u64) << 32) | rel);
                    ordinal += 1;
                    if batch.len() == LOAD_BATCH_POSITIONS {
                        let full = std::mem::replace(&mut batch, next());
                        if filled.send((full, base)).is_err() {
                            return ordinal;
                        }
                    }
                }
                bitmap.retire();
            }
            if !batch.is_empty() {
                let _ = filled.send((batch, base));
            }
            ordinal
        });
        for (batch, base) in batches {
            ordinary_batch(&ctx, &mut builder, &fingerprints, &batch, base);
            let _ = used.send(batch);
        }
        drop(used);
        match walker.join() {
            Ok(ordinal) => ordinal,
            Err(panic) => std::panic::resume_unwind(panic),
        }
    });
    let mut base = ordinal;
    let mut batch = Vec::with_capacity(LOAD_BATCH_POSITIONS);
    for bitmap in km {
        for position in bitmap.iter() {
            if batch.is_empty() {
                base = ordinal;
            }
            batch.push(position);
            ordinal += 1;
            if batch.len() == LOAD_BATCH_POSITIONS {
                km_batch(&ctx, &mut builder, &fingerprints, &batch, base);
                batch.clear();
            }
        }
        if !batch.is_empty() {
            km_batch(&ctx, &mut builder, &fingerprints, &batch, base);
            batch.clear();
        }
        bitmap.retire();
    }
    crate::index::scratch_pages::retire(batch);
    for &(minimizer, position) in &specials {
        if let Some(bucket) = ctx.mphf.lookup(&minimizer.to_le_bytes()) {
            fingerprints[bucket as usize].store(DISABLED, Ordering::Relaxed);
            builder.record_raw(bucket as usize, position, ordinal);
        }
        ordinal += 1;
    }
    crate::index::scratch_pages::retire(specials);
    debug_assert_eq!(ordinal as usize, input);
    drop(_count);
    let _fill = timing::scoped(Stage::MinimizerFillPass);
    (builder.finish(ctx.pool), fingerprints)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn records_and_finalization_preserve_zero_positions_full_specials_and_encounter_order() {
        let mut radix_records = Vec::new();
        let mut radix_events = Vec::new();
        for bucket in [0, 1, 255, 256, 1 << 25, ORD_LIMIT - 1] {
            for ordinal in [0, 1, LOCAL_MASK as u32] {
                radix_records.push(LookupRecord::new(bucket as u32, ordinal, 0, 1));
                radix_events.push(Event::new(bucket, ordinal, 0));
            }
        }
        radix_records.reverse();
        radix_events.reverse();
        let shift = Grouped::shift(ORD_LIMIT);
        let grouped = Grouped::new(&radix_records, shift);
        for group in 0..1 << Grouped::GROUP_BITS {
            assert!(
                grouped
                    .group(group)
                    .iter()
                    .map(|record| record.key())
                    .eq(radix_records
                        .iter()
                        .map(|record| record.key())
                        .filter(|key| (key >> LOCAL_BITS) as usize >> shift == group))
            );
        }
        let mut expected: Vec<_> = radix_events.iter().map(|event| event.key).collect();
        expected.sort_unstable();
        radix_events
            .radix_sort_builder()
            .with_parallel(false)
            .with_single_threaded_tuner()
            .sort();
        assert_eq!(
            radix_events
                .iter()
                .map(|event| event.key)
                .collect::<Vec<_>>(),
            expected
        );
        for fingerprint in [0, 1, 254, 255, 256, 4094, DISABLED] {
            let record = LookupRecord::new(
                (ORD_LIMIT - 1) as u32,
                LOCAL_MASK as u32,
                ((UID_LIMIT - 1) as u64) << 16 | 65535 | (1 << 37),
                fingerprint,
            );
            assert_eq!(record.bucket(), ORD_LIMIT - 1);
            assert_eq!(record.local(), LOCAL_MASK as u32);
            assert_eq!(
                record.position(),
                ((UID_LIMIT - 1) as u64) << 16 | 65535 | (1 << 37)
            );
            assert_eq!(record.fingerprint(), fingerprint);
        }
        builder_layout_preserves_positions::<false>();
        builder_layout_preserves_positions::<true>();
    }

    #[test]
    fn wide_layout_round_trips_unitig_ids_beyond_21_bits() {
        for uid in [
            0u64,
            1,
            (1 << 21) - 2,
            (1 << 21) - 1,
            1 << 21,
            2_586_192,
            (1 << 22) - 2,
        ] {
            for rel in [0u64, 1, 65535] {
                let position = (uid << 32) | rel;
                let code = position_code::<true>(position).expect("wide code");
                assert_eq!(decode_position::<true>(code), position);
                assert_ne!(code << ORD_BITS & multi_tag::<true>(), multi_tag::<true>());
            }
        }
        // The all-ones ID is reserved for multi-position buckets, and KM-flagged
        // positions are never encoded inline by the wide layout.
        assert!(position_code::<true>(((1u64 << 22) - 1) << 32).is_none());
        assert!(position_code::<true>(0x8000_0001).is_none());
        assert!(position_code::<false>(1u64 << 21 << 32).is_none());
    }

    fn builder_layout_preserves_positions<const W: bool>() {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let cases = [
            (1, 0),
            (3, (2 << 32) | 3),
            (1, (4 << 32) | 9),
            (1, 0x8000_0008),
            (3, 0xffff_ffff_0000_0001),
            (1, u64::MAX),
            (2, (7 << 32) | 0x8000_0001),
            (4, (1 << 32) | 1),
            (4, (2 << 32) | 2),
        ];
        for len in [0, 1, cases.len()] {
            let mut builder = Builder::<W>::new(5, len);
            let mut expected = vec![Vec::new(); 5];
            for (ordinal, &(bucket, position)) in cases[..len].iter().enumerate().rev() {
                builder.record_raw(bucket, position, ordinal as u32);
            }
            for &(bucket, position) in &cases[..len] {
                expected[bucket].push(position);
            }
            let index = builder.finish(&pool);
            for (bucket, expected) in expected.iter().enumerate() {
                assert_eq!(index.get(bucket), expected);
                assert_eq!(
                    index.get_with_overcrowded(bucket).1,
                    expected
                        .iter()
                        .any(|&p| p >> 32 == u32::MAX as u64 && p & 0x8000_0000 != 0)
                );
            }
        }
        for workers in [1, 2, 8] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            let mut serial = Builder::<W>::new(17, 500);
            let mut parallel = Builder::<W>::new(17, 500);
            let serial_fp: Vec<_> = (0..17).map(|_| AtomicU16::new(0)).collect();
            let parallel_fp: Vec<_> = (0..17).map(|_| AtomicU16::new(0)).collect();
            serial.record_raw(4, u64::MAX, 0);
            parallel.record_raw(4, u64::MAX, 0);
            for fp in [&serial_fp, &parallel_fp] {
                fp[4].store(DISABLED, Ordering::Relaxed);
            }
            let chunks: Vec<Grouped> = (0..3)
                .map(|chunk| {
                    let records: Vec<_> = (0..128)
                        .map(|i| {
                            LookupRecord::new(
                                (i * 7 % 17) as u32,
                                (chunk * 128 + i) as u32,
                                ((i as u64) << 16) | (chunk as u64) | (u64::from(i % 3 == 0) << 37),
                                ((i * 31 + chunk * 1365) % 4094 + 1) as u16,
                            )
                        })
                        .collect();
                    Grouped::new(&records, Grouped::shift(17))
                })
                .collect();
            for base in [37, 1000] {
                for chunk in &chunks {
                    for &record in &chunk.records {
                        fingerprints::observe_serial(
                            &serial_fp[record.bucket()],
                            record.fingerprint(),
                        );
                        serial.record_code(
                            record.bucket(),
                            record.position(),
                            base + record.local(),
                        );
                    }
                }
                merge_ordinary_chunks::<W>(&pool, &mut parallel, &parallel_fp, &chunks, base);
            }
            let serial = serial.finish(&pool);
            let parallel = parallel.finish(&pool);
            for bucket in 0..17 {
                assert_eq!(
                    parallel.get_with_overcrowded(bucket),
                    serial.get_with_overcrowded(bucket)
                );
                assert_eq!(
                    parallel_fp[bucket].load(Ordering::Relaxed),
                    serial_fp[bucket].load(Ordering::Relaxed)
                );
            }
        }
    }
}
