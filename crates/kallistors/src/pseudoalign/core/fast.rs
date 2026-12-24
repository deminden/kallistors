mod lookahead;
mod matching;
mod pair_cache;
use lookahead::Lookahead;
use pair_cache::PairData;
pub(crate) use pair_cache::ScopedEcPairs;
mod rescue;
mod scanner;
mod seen;
pub(crate) use seen::{Reuse, SeenReads};

use matching::{all_ascii_uppercase, match_kmer_at_pos_fast_with_codes};
use scanner::ec_for_read_bifrost_fast_with_cache;

use super::super::BorrowedReadEc;
use super::super::debug::{
    DroppedHitTrace, JumpDecisionTrace, MinimizerCandidateTrace, ReadDebugState,
    format_positions_sample,
};
use super::super::ec::{
    KmerPairCursor, encode_kmer_pair, encoded_kmer_at_or_after, intersect_sorted,
    intersect_sorted_in_place,
};
use super::super::minimizers::minimizer_tail_for_encoded;
use super::super::{BifrostIndex, Hit, MatchInfo, PseudoalignOptions, ReadEc, Strand};
use super::matcher::{
    jump_distance_for_match, match_kmer_at_pos, match_kmer_direct,
    match_unitig_candidate_encoded_typed, special_unitig_for_kmer,
};
use super::runtime::{
    DISABLE_MATCH_CACHE, DISABLE_MINIMIZER_CACHE, FastKmerMatch, MphfLookupCache,
    block_index_for_position_fast, ec_slice, env_flag, minimizer_bucket_has_overcrowded_marker,
    minimizer_bucket_idx, minimizer_bucket_with_fingerprint,
    minimizer_candidates_cached_into_with_code, minimizer_candidates_single_cell, minimizer_hex,
    onlist_cardinality,
};

// The lazy final-hit fold shares this prefix. Keep an immutable graph slice
// until an actually different constraint requires writable intersection storage.
struct OnlineIntersection<'index, 'scratch> {
    initial: Option<&'index [u32]>,
    owned: &'scratch mut Vec<u32>,
    pairs: Option<&'scratch mut PairData>,
    reuse: Option<&'scratch mut Reuse>,
    /// List to intersect with once its answer in `reuse` has arrived.
    pending: Option<(seen::ReadKey, &'index [u32])>,
}
impl std::ops::Deref for OnlineIntersection<'_, '_> {
    type Target = [u32];
    fn deref(&self) -> &[u32] {
        self.initial.unwrap_or(self.owned)
    }
}
impl<'index> OnlineIntersection<'index, '_> {
    fn initialize(&mut self, ec: &'index [u32]) {
        self.initial = Some(ec);
    }
    /// `intersect`, but the last list can wait for `settle`. An intersection
    /// that turns out empty rejects the read whenever that is seen.
    #[inline(always)]
    fn intersect_later(&mut self, ec: &'index [u32]) {
        self.settle();
        match (&self.reuse, self.initial) {
            (Some(reuse), Some(initial)) if !initial.is_empty() => {
                if !std::ptr::eq(initial, ec) {
                    self.pending = Some((reuse.request(initial, ec), ec));
                }
            }
            (_, Some([])) => {}
            _ => self.intersect(ec),
        }
    }
    #[inline(always)]
    fn settle(&mut self) {
        if let Some((key, ec)) = self.pending.take()
            && let (Some(reuse), Some(initial)) = (&mut self.reuse, self.initial)
        {
            self.initial = reuse.requested(key, initial, ec, self.owned);
            if self.initial.is_some() {
                self.owned.clear();
            }
        }
    }
    #[inline(always)]
    fn intersect(&mut self, ec: &'index [u32]) {
        let initial = self.initial;
        if let (Some(reuse), Some(initial)) = (&mut self.reuse, initial) {
            // A result without room for a permanent copy stays in `owned`.
            self.initial = reuse.intersect(initial, ec, self.owned);
            if self.initial.is_some() {
                self.owned.clear();
            }
            return;
        }
        let key = self.pairs.as_ref().and_then(|_| {
            self.owned
                .is_empty()
                .then_some(initial)
                .flatten()
                .and_then(|a| pair_cache::Key::eligible(a, ec))
        });
        if let (Some(key), Some(initial), Some(pairs)) = (key, initial, self.pairs.as_deref())
            && pairs.apply(key, initial, ec, &mut self.initial, self.owned)
        {
            return;
        }
        self.intersect_original(ec);
        if let (Some(key), Some(initial), Some(pairs)) = (key, initial, self.pairs.as_deref_mut()) {
            pairs.remember(key, initial, ec, self.initial, self.owned);
        }
    }
    #[inline(always)]
    fn intersect_original(&mut self, ec: &'index [u32]) {
        if let Some(initial) = self.initial {
            if std::ptr::eq(initial, ec) || initial == ec {
                return;
            }
            if super::super::packed::is_packed(initial) {
                intersect_sorted(initial, ec, self.owned);
                self.initial = [initial, ec].into_iter().find(|list| self.owned == list);
                if self.initial.is_some() {
                    self.owned.clear();
                }
                return;
            }
            // Nonoverlapping transcript ranges prove rejection before a copy.
            if initial.is_empty()
                || ec.is_empty()
                || initial[0] > ec[ec.len() - 1]
                || ec[0] > initial[initial.len() - 1]
            {
                self.initial = Some(&initial[..0]);
                return;
            }
            let (shorter, longer) = if initial.len() <= ec.len() {
                (initial, ec)
            } else {
                (ec, initial)
            };
            // Many adjacent transcript annotations add/remove alternatives. A
            // subset is already the exact intersection and can remain borrowed.
            intersect_sorted(shorter, longer, self.owned);
            if self.owned.len() == shorter.len() {
                self.owned.clear();
                self.initial = Some(shorter);
            } else {
                self.initial = None;
            }
        } else {
            intersect_sorted_in_place(self.owned, ec);
        }
    }
}

#[derive(Default)]
pub(super) struct FastScannerScratch {
    min_candidates: Vec<([u8; 8], usize)>,
    jump_candidates: Vec<([u8; 8], usize)>,
    online_intersection: Vec<u32>,
    pairs: Option<Box<PairData>>,
    reuse: Option<Reuse>,
    /// Where the next scan starts. No k-mer before it is in the graph.
    first: usize,
}

impl FastScannerScratch {
    fn clear(&mut self) {
        self.min_candidates.clear();
        self.jump_candidates.clear();
        self.online_intersection.clear();
    }
}

pub(crate) fn ec_for_read_bifrost_fast(
    index: &BifrostIndex,
    seq: &[u8],
    strand: Strand,
    dbg: Option<&mut ReadDebugState>,
    options: PseudoalignOptions,
) -> Option<ReadEc> {
    super::runtime::with_mphf_lookup_cache(|cache| {
        // Reuse one heap owner instead of moving three Vec headers twice.
        // Default recovery preserves usability after an unwinding scanner.
        let mut scratch = cache.scan_scratch.take().unwrap_or_default();
        scratch.clear();
        let result = if dbg.is_some() {
            ec_for_read_bifrost_fast_with_cache::<true, false, true>(
                index,
                seq,
                strand,
                dbg,
                options,
                cache,
                &mut scratch,
            )
        } else {
            ec_for_read_bifrost_fast_with_cache::<false, false, true>(
                index,
                seq,
                strand,
                dbg,
                options,
                cache,
                &mut scratch,
            )
        };
        cache.scan_scratch = Some(scratch);
        result.map(BorrowedReadEc::into_owned)
    })
}

#[inline(always)]
pub(super) fn ec_for_read_bifrost_fast_counting_borrowed<'index, const PLACEMENT: bool>(
    index: &'index BifrostIndex,
    seq: &[u8],
    strand: Strand,
    options: PseudoalignOptions,
) -> Option<BorrowedReadEc<'index>> {
    super::runtime::with_mphf_lookup_cache(|cache| {
        // Reuse one heap owner instead of moving three Vec headers twice.
        // Default recovery preserves usability after an unwinding scanner.
        let mut scratch = cache.scan_scratch.take().unwrap_or_default();
        scratch.clear();
        let result = ec_for_read_bifrost_fast_with_cache::<false, true, PLACEMENT>(
            index,
            seq,
            strand,
            None,
            options,
            cache,
            &mut scratch,
        );
        cache.scan_scratch = Some(scratch);
        result
    })
}

// Scope existing per-thread state over an ordered sequence batch. The same
// scanner handles every read; reset/diagnostic/alternate paths keep old calls.
pub(crate) fn try_single_counting_batch<'index>(
    index: &'index BifrostIndex,
    batch: &crate::io::PackedSeqBatch,
    strand: Strand,
    options: PseudoalignOptions,
    pairs: &mut ScopedEcPairs<'index>,
    filter: impl Fn(BorrowedReadEc<'index>) -> std::borrow::Cow<'index, [u32]>,
    mut count: impl FnMut(&[u32], bool),
) -> bool {
    if index.k == 0
        || super::super::reset_all_caches_per_read()
        || options.investigation.any_enabled()
        || !super::runtime::fast_path_enabled(index, false, options)
    {
        return false;
    }
    super::runtime::ensure_cache_context(index);
    super::runtime::with_mphf_lookup_cache(|cache| {
        let mut scratch = cache.scan_scratch.take().unwrap_or_default();
        let pair_scope_entered = pairs.enter(index, &mut scratch.pairs);
        let prefetch = index.k == 31
            && index.g == 23
            && cache.prefetch_match_capacity()
            && !super::runtime::env_flag(
                &super::runtime::DISABLE_MATCH_CACHE,
                "KALLISTORS_DISABLE_MATCH_CACHE",
            );
        if prefetch {
            std::mem::swap(pairs.reuse(), &mut scratch.reuse);
        }
        let table = scratch
            .reuse
            .as_ref()
            .map(|reuse| std::sync::Arc::clone(&reuse.table));
        let table = table.as_deref();
        let mut ahead = Lookahead::<1>::new();
        if prefetch {
            for idx in 0..lookahead::DEPTH.min(batch.len()) {
                ahead.advance(index, cache, table, |at| [batch.seq(at)]);
                ahead.start(cache, table, idx, [batch.seq(idx)]);
            }
        }
        for (idx, record) in batch.records().enumerate() {
            let ([key], first) = (ahead.keys(idx), ahead.first(idx));
            if prefetch {
                ahead.advance(index, cache, table, |at| [batch.seq(at)]);
                let next = idx + lookahead::DEPTH;
                if next < batch.len() {
                    ahead.start(cache, table, next, [batch.seq(next)]);
                }
            }
            if record.seq.len() < index.k {
                count(&[], false);
                continue;
            }
            if let Some(table) = table
                && let Some(known) = table.get_list(key)
            {
                count(known, true);
                continue;
            }
            scratch.clear();
            [scratch.first] = first;
            let ec = ec_for_read_bifrost_fast_with_cache::<false, true, true>(
                index,
                record.seq,
                strand,
                None,
                options,
                cache,
                &mut scratch,
            )
            .map_or(std::borrow::Cow::Borrowed(&[][..]), &filter);
            let mut list = None;
            if let Some(reuse) = &mut scratch.reuse {
                let permanent = match ec {
                    std::borrow::Cow::Borrowed(ec) => Some(ec),
                    std::borrow::Cow::Owned(_) => None,
                };
                list = reuse
                    .table
                    .store(key, &ec, permanent, false, &mut reuse.lists);
            }
            count(list.unwrap_or(&ec), list.is_some());
        }
        if prefetch {
            std::mem::swap(pairs.reuse(), &mut scratch.reuse);
        }
        if pair_scope_entered {
            pairs.leave(&mut scratch.pairs);
        } else {
            scratch.pairs = None;
        }
        cache.scan_scratch = Some(scratch);
    });
    true
}

/// Whether `try_paired_counting_batch` accepts this index and policy.
pub(crate) fn paired_counting_batch_supported(
    index: &BifrostIndex,
    options: PseudoalignOptions,
) -> bool {
    index.k != 0
        && !super::super::reset_all_caches_per_read()
        && !options.investigation.any_enabled()
        && super::runtime::fast_path_enabled(index, false, options)
}

// Use the established read scanner with one cache/scratch borrow per ordered
// batch. Filtering mate one before scanning mate two preserves hard rejection
// and the existing cache access order. The caller has exhausted sampling.
#[allow(clippy::too_many_arguments)]
pub(crate) fn try_paired_counting_batch<'index>(
    index: &'index BifrostIndex,
    left: &crate::io::PackedSeqBatch,
    right: &crate::io::PackedSeqBatch,
    range: std::ops::Range<usize>,
    strand: Strand,
    options: PseudoalignOptions,
    placement: bool,
    pairs: &mut ScopedEcPairs<'index>,
    count: impl FnMut(
        Option<BorrowedReadEc<'index>>,
        Option<BorrowedReadEc<'index>>,
        Option<&mut Reuse>,
    ),
) -> bool {
    if !paired_counting_batch_supported(index, options) {
        return false;
    }
    super::runtime::ensure_cache_context(index);
    if placement || options.strand_specific.is_some() {
        paired_counting_batch_with_cache::<true>(
            index, left, right, range, strand, options, !placement, pairs, count,
        );
    } else {
        paired_counting_batch_with_cache::<false>(
            index, left, right, range, strand, options, !placement, pairs, count,
        );
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn paired_counting_batch_with_cache<'index, const PLACEMENT: bool>(
    index: &'index BifrostIndex,
    left: &crate::io::PackedSeqBatch,
    right: &crate::io::PackedSeqBatch,
    range: std::ops::Range<usize>,
    strand: Strand,
    options: PseudoalignOptions,
    reuse: bool,
    pairs: &mut ScopedEcPairs<'index>,
    mut count: impl FnMut(
        Option<BorrowedReadEc<'index>>,
        Option<BorrowedReadEc<'index>>,
        Option<&mut Reuse>,
    ),
) {
    super::runtime::with_mphf_lookup_cache(|cache| {
        let mut scratch = cache.scan_scratch.take().unwrap_or_default();
        let pair_scope_entered = pairs.enter(index, &mut scratch.pairs);
        let prefetch = index.k == 31
            && index.g == 23
            && cache.prefetch_match_capacity()
            && !super::runtime::env_flag(
                &super::runtime::DISABLE_MATCH_CACHE,
                "KALLISTORS_DISABLE_MATCH_CACHE",
            );
        // Answers do not include placements, so a run that still samples
        // fragment lengths maps every read.
        if reuse && prefetch {
            std::mem::swap(pairs.reuse(), &mut scratch.reuse);
        }
        let table = scratch
            .reuse
            .as_ref()
            .map(|reuse| std::sync::Arc::clone(&reuse.table));
        let table = table.as_deref();
        let end = range.end;
        let mut ahead = Lookahead::<2>::new();
        // SAFETY: only called with positions inside the validated range.
        let mates = |at| unsafe { [left.seq_unchecked(at), right.seq_unchecked(at)] };
        if prefetch {
            for next in range.start..(range.start + lookahead::DEPTH).min(end) {
                ahead.advance(index, cache, table, mates);
                ahead.start(cache, table, next, mates(next));
            }
        }
        for idx in range {
            let (keys, first) = (ahead.keys(idx), ahead.first(idx));
            if prefetch {
                ahead.advance(index, cache, table, mates);
                let next = idx + lookahead::DEPTH;
                if next < end {
                    ahead.start(cache, table, next, mates(next));
                }
            }
            let mut answer = |mate: usize| {
                let seq = mates(idx)[mate];
                if seq.len() < index.k {
                    return None;
                }
                if let Some(table) = table
                    && let Some(known) = table.get(keys[mate])
                {
                    return known;
                }
                scratch.clear();
                scratch.first = first[mate];
                let mut read = ec_for_read_bifrost_fast_with_cache::<false, true, PLACEMENT>(
                    index,
                    seq,
                    strand,
                    None,
                    options,
                    cache,
                    &mut scratch,
                )
                .map(|read| match options.strand_specific {
                    Some(mode) => read.filter_strand(index, mode, mate == 0),
                    None => read,
                });
                if let Some(reuse) = &mut scratch.reuse {
                    let (ec, permanent, rejected) = match &read {
                        Some(read) => (read.ec(), read.borrowed, read.read.hard_reject_pair),
                        None => (&[][..], None, false),
                    };
                    let key = keys[mate];
                    let list = reuse
                        .table
                        .store(key, ec, permanent, rejected, &mut reuse.lists);
                    if let (Some(read), Some(list)) = (&mut read, list) {
                        read.borrowed = Some(list);
                    }
                }
                read
            };
            let a = answer(0);
            if a.as_ref().is_some_and(|read| read.read.hard_reject_pair) {
                count(a, None, None);
                continue;
            }
            let b = answer(1);
            count(a, b, scratch.reuse.as_mut());
        }
        if reuse && prefetch {
            std::mem::swap(pairs.reuse(), &mut scratch.reuse);
        }
        if pair_scope_entered {
            pairs.leave(&mut scratch.pairs);
        } else {
            scratch.pairs = None;
        }
        cache.scan_scratch = Some(scratch);
    });
}

#[cfg(test)]
mod uppercase_tests {
    use super::all_ascii_uppercase;
    #[test]
    fn uppercase_vectors_match_scalar_for_all_bytes_and_record_tails() {
        for len in [
            0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 95, 100, 127, 128, 129, 257,
        ] {
            let mut input = vec![b'N'; len];
            assert!(all_ascii_uppercase(&input));
            for position in 0..len {
                for value in 0..=u8::MAX {
                    input[position] = value;
                    assert_eq!(
                        all_ascii_uppercase(&input),
                        input.iter().all(u8::is_ascii_uppercase),
                        "{len} {position} {value}"
                    );
                }
                input[position] = b'N';
            }
        }
    }
}

#[cfg(test)]
mod borrowed_prefix_tests {
    use super::*;
    #[test]
    fn borrowed_prefix_materializes_only_when_a_constraint_changes() {
        let original = [1, 1, 3, 7];
        let same = [1, 1, 3, 7];
        let mut scratch = Vec::new();
        let mut online = OnlineIntersection {
            initial: None,
            owned: &mut scratch,
            pairs: None,
            reuse: None,
            pending: None,
        };
        online.initialize(&original);
        online.intersect(&same);
        assert!(online.initial.is_some());
        assert_eq!(&*online, &original);
        online.intersect(&[1, 3, 3, 8]);
        assert!(online.initial.is_none());
        assert_eq!(&*online, &[1, 3]);
        online.intersect(&[3]);
        assert_eq!(&*online, &[3]);
        online.intersect(&[]);
        assert!(online.is_empty());
        let mut multisets: Vec<Vec<u32>> = (0..81)
            .map(|mut code| {
                let mut values = Vec::new();
                for value in 0..4 {
                    for _ in 0..code % 3 {
                        values.push(value);
                    }
                    code /= 3;
                }
                values
            })
            .collect();
        multisets.extend([(0..256).collect(), vec![15, 15], vec![255], vec![254, 256]]);
        // Exercise equal blocks before/after internal gaps and scalar tails.
        // The existing independent intersection oracle also checks ownership.
        multisets.push((0..64).collect());
        for removed in [0, 1, 3, 4, 7, 8, 15, 31, 63] {
            multisets.push((0..64).filter(|&value| value != removed).collect());
        }
        let duplicates: Vec<_> = (0..32).flat_map(|value| [value, value]).collect();
        multisets.push(duplicates.clone());
        for removed in [1, 7, 31, 62] {
            let mut values = duplicates.clone();
            values.remove(removed);
            multisets.push(values);
        }
        for left in &multisets {
            for right in &multisets {
                let mut expected = Vec::new();
                super::super::super::ec::intersect_sorted(left, right, &mut expected);
                let mut scratch = Vec::new();
                let mut intersection = OnlineIntersection {
                    initial: Some(left),
                    owned: &mut scratch,
                    pairs: None,
                    reuse: None,
                    pending: None,
                };
                intersection.intersect(right);
                assert_eq!(&*intersection, &expected);
                if expected == *left || expected == *right {
                    assert!(intersection.initial.is_some());
                }
            }
        }
    }
}
