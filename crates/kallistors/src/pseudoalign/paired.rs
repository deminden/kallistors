pub use super::diagnostics::trace_read_pair_bifrost;
use super::diagnostics::{PairedFinalTraceRow, PairedFinalTraceWriter};
use super::utils::EcCountMap;

use crate::bias::BiasCounts;
use crate::io::{PackedSeqBatch, ReadSource};
use crate::{Error, Result};

pub(super) mod mates;
mod sampling;
pub(crate) use sampling::{FragmentLengthSampler, add_fragment_lengths};

use super::{
    BifrostIndex, DebugFailReason, DebugReport, EcCounts, FragmentLengthStats, KmerEcIndex,
    PseudoalignOptions, ReadDebugState, Strand,
};

pub fn pseudoalign_paired_naive<R1: ReadSource, R2: ReadSource>(
    index: &KmerEcIndex,
    reader1: &mut R1,
    reader2: &mut R2,
) -> Result<EcCounts> {
    let mut ec_list: Vec<Vec<u32>> = Vec::new();
    let mut ec_map: EcCountMap = EcCountMap::default();
    let mut counts: Vec<u32> = Vec::new();
    let mut reads_processed = 0u64;
    let mut reads_aligned = 0u64;

    loop {
        let r1 = reader1.next_record();
        let r2 = reader2.next_record();
        match (r1, r2) {
            (None, None) => break,
            (Some(_), None) | (None, Some(_)) => {
                return Err(Error::InvalidFormat("paired FASTQ length mismatch".into()));
            }
            (Some(a), Some(b)) => {
                let a = a?;
                let b = b?;
                if super::reset_all_caches_per_read() {
                    super::reset_thread_local_caches();
                }
                reads_processed += 1;
                let ec1 = ec_for_read_naive(index, &a.seq);
                let ec2 = ec_for_read_naive(index, &b.seq);
                let mut merged = Vec::new();
                match (ec1.as_ref(), ec2.as_ref()) {
                    (None, None) => continue,
                    (Some(ec), None) | (None, Some(ec)) => merged.extend_from_slice(ec),
                    (Some(left), Some(right)) => {
                        super::intersect_sorted(left, right, &mut merged);
                    }
                }
                if merged.is_empty() {
                    continue;
                }
                reads_aligned += 1;
                let ec_id = match ec_map.get(&merged, &ec_list) {
                    Some(id) => id,
                    None => {
                        let id = ec_list.len();
                        ec_map.insert(&merged, id);
                        ec_list.push(merged.clone());
                        counts.push(0);
                        id
                    }
                };
                counts[ec_id] += 1;
            }
        }
    }

    Ok(EcCounts {
        ec_list,
        counts,
        reads_processed,
        reads_aligned,
        bias: None,
        fragment_length_stats: None,
        fragment_length_hist: None,
    })
}

pub fn pseudoalign_paired_bifrost_with_strand<R1: ReadSource, R2: ReadSource>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
) -> Result<EcCounts> {
    pseudoalign_paired_bifrost_inner(
        index,
        reader1,
        reader2,
        strand,
        None,
        PseudoalignOptions::default(),
    )
}

pub fn pseudoalign_paired_bifrost_debug_with_strand<R1: ReadSource, R2: ReadSource>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
    max_traces: usize,
) -> Result<(EcCounts, DebugReport)> {
    let mut report = DebugReport::new(max_traces);
    let counts = pseudoalign_paired_bifrost_inner(
        index,
        reader1,
        reader2,
        strand,
        Some(&mut report),
        PseudoalignOptions::default(),
    )?;
    Ok((counts, report))
}

pub fn pseudoalign_paired_bifrost_with_options<R1: ReadSource, R2: ReadSource>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
    options: PseudoalignOptions,
) -> Result<EcCounts> {
    pseudoalign_paired_bifrost_inner(index, reader1, reader2, strand, None, options)
}

pub fn pseudoalign_paired_bifrost_debug_with_options<R1: ReadSource, R2: ReadSource>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
    max_traces: usize,
    options: PseudoalignOptions,
) -> Result<(EcCounts, DebugReport)> {
    let mut report = DebugReport::new(max_traces);
    let counts = pseudoalign_paired_bifrost_inner(
        index,
        reader1,
        reader2,
        strand,
        Some(&mut report),
        options,
    )?;
    Ok((counts, report))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn pseudoalign_paired_bifrost_batch_into<'index>(
    index: &'index BifrostIndex,
    left_batch: &PackedSeqBatch,
    right_batch: &PackedSeqBatch,
    read_range: std::ops::Range<usize>,
    strand: Strand,
    options: PseudoalignOptions,
    counts: &mut EcCounts,
    ec_map: &mut EcCountMap,
    sampling: Option<&FragmentLengthSampler>,
    pairs: &mut super::core::ScopedEcPairs<'index>,
    oriented: Option<&mut super::oriented::Tallies>,
) -> Result<()> {
    if left_batch.len() != right_batch.len() {
        return Err(Error::InvalidFormat("paired FASTQ length mismatch".into()));
    }
    if read_range.start > read_range.end || read_range.end > left_batch.len() {
        return Err(Error::InvalidFormat(
            "paired FASTQ batch range out of bounds".into(),
        ));
    }
    let mut frag_stats = counts.fragment_length_stats.take().unwrap_or_default();
    let mut frag_hist = counts
        .fragment_length_hist
        .take()
        .unwrap_or_else(|| vec![0u32; super::MAX_FRAG_LEN as usize]);

    let fragment_budget = sampling.map_or(usize::MAX, FragmentLengthSampler::remaining);
    let mut sampled = 0;
    let mut observe = |length: usize| {
        if let Some(recorded) = sampling.and_then(|sampler| sampler.recorded.as_ref()) {
            recorded
                .lock()
                .expect("fragment record")
                .push(length as u32);
        } else {
            frag_hist[length] = frag_hist[length].saturating_add(1);
            frag_stats.add(length as f64);
        }
        sampled += 1;
        sampled < fragment_budget
    };
    if let Some(tallies) = oriented {
        count_paired_oriented_batch(
            index,
            [left_batch, right_batch],
            read_range,
            options,
            counts,
            pairs,
            tallies,
            (fragment_budget != 0).then_some(&mut observe),
        );
        if let Some(sampler) = sampling {
            sampler.submit(sampled);
        }
        counts.fragment_length_stats = (frag_stats.count() > 0).then_some(frag_stats);
        counts.fragment_length_hist = counts.fragment_length_stats.as_ref().map(|_| frag_hist);
        return Ok(());
    }
    // Fragment sampling reads only each mate's EC and best placement, which the
    // borrowed scanner also keeps. Bias observations still need full records.
    if (fragment_budget == 0 || super::core::paired_counting_batch_supported(index, options))
        && !super::bias_sampling_pending(counts.bias.as_ref(), options.max_bias)
        && super::counting_filters_supported(index, options)
        && !index.use_shade
        && !options.do_union
        && !options.dfk_onlist
    {
        count_paired_borrowed_batch(
            index,
            left_batch,
            right_batch,
            read_range,
            strand,
            options,
            counts,
            ec_map,
            pairs,
            (fragment_budget != 0).then_some(&mut observe),
        );
        if let Some(sampler) = sampling {
            sampler.submit(sampled);
        }
        counts.fragment_length_stats = (frag_stats.count() > 0).then_some(frag_stats);
        counts.fragment_length_hist = counts.fragment_length_stats.as_ref().map(|_| frag_hist);
        return Ok(());
    }

    let mut sampling_open = fragment_budget != 0;
    let mut merged = Vec::new();
    // Sampling reads only each mate's EC and best placement, which the
    // counting scanner also keeps; strand, shade, union and on-list modes use
    // the full hit list, so they keep the complete scanner.
    let placement_counting = options.strand_specific.is_none()
        && !options.do_union
        && !options.dfk_onlist
        && !index.use_shade;
    for idx in read_range {
        let a_seq = unsafe { left_batch.seq_unchecked(idx) };
        let b_seq = unsafe { right_batch.seq_unchecked(idx) };
        if super::reset_all_caches_per_read() {
            super::reset_thread_local_caches();
        }
        counts.reads_processed = counts.reads_processed.saturating_add(1);

        let count_only = fragment_budget == 0
            && !super::bias_sampling_pending(counts.bias.as_ref(), options.max_bias)
            && super::counting_filters_supported(index, options);
        let scan = |seq: &[u8]| {
            if count_only {
                super::core::ec_for_read_bifrost_counting(index, seq, strand, options)
            } else if placement_counting {
                super::core::ec_for_read_bifrost_single(index, seq, strand, options)
            } else {
                super::ec_for_read_bifrost(index, seq, strand, None, options)
            }
        };
        let mut ec1 = scan(a_seq);
        // A hard rejection of either mate always rejects the pair. Both FASTQ
        // records have already been parsed and this pair is already counted.
        if ec1.as_ref().is_some_and(|ec| ec.hard_reject_pair) {
            continue;
        }
        let mut ec2 = scan(b_seq);
        if ec1.is_none() && ec2.is_none() {
            continue;
        }
        if !mates::settle(index, [&mut ec1, &mut ec2], options, &mut None, [b"", b""])
            || !mates::merge(index, [&mut ec1, &mut ec2], options, &mut merged)
        {
            continue;
        }
        let pair = [&ec1, &ec2];
        mates::add_shades(index, pair, &mut merged);
        if sampling_open && let Some(length) = mates::fragment_length(index, pair, &merged) {
            sampling_open = observe(length);
        }
        mates::observe_bias(index, pair, &mut counts.bias, options);

        counts.reads_aligned = counts.reads_aligned.saturating_add(1);
        super::utils::add_ec_count_slice(counts, ec_map, &merged, false);
    }
    if let Some(sampler) = sampling {
        sampler.submit(sampled);
    }
    counts.fragment_length_stats = (frag_stats.count() > 0).then_some(frag_stats);
    counts.fragment_length_hist = counts.fragment_length_stats.as_ref().map(|_| frag_hist);
    Ok(())
}

/// `count_paired_borrowed_batch` for both library orientations. The caller has
/// checked the options with `oriented::check` and the range.
#[allow(clippy::too_many_arguments)]
fn count_paired_oriented_batch<'index>(
    index: &'index BifrostIndex,
    [left, right]: [&PackedSeqBatch; 2],
    range: std::ops::Range<usize>,
    options: PseudoalignOptions,
    counts: &mut EcCounts,
    pairs: &mut super::core::ScopedEcPairs<'index>,
    tallies: &mut super::oriented::Tallies,
    mut observe: Option<&mut dyn FnMut(usize) -> bool>,
) {
    super::core::oriented_batch(
        index,
        // SAFETY: only called with positions inside the validated range.
        |at| unsafe { [left.seq_unchecked(at), right.seq_unchecked(at)] },
        range,
        options,
        // Known answers have no placements to sample lengths from.
        observe.is_none(),
        pairs,
        |mates, reuse| {
            counts.reads_processed = counts.reads_processed.saturating_add(1);
            let counted = tallies.count(mates, reuse, options.strand_specific, |ec, mates| {
                if let (Some(sample), [Some(a), Some(b)]) = (observe.as_mut(), mates)
                    && !a.read.ec().is_empty()
                    && !b.read.ec().is_empty()
                    && let Some(tr) = super::packed::single(ec)
                    && let Some(length) =
                        estimate_fragment_length_for_pair(index, tr, &a.read.read, &b.read.read)
                    && (length as usize) < super::MAX_FRAG_LEN as usize
                    && !sample(length as usize)
                {
                    observe = None;
                }
            });
            counts.reads_aligned = counts.reads_aligned.saturating_add(u64::from(counted));
        },
    );
}

// This caller has validated the paired range. `observe` receives fragment
// lengths in read order until it returns false.
// The index stays immutably borrowed while both mate EC views are consumed.
#[allow(clippy::too_many_arguments)]
fn count_paired_borrowed_batch<'index>(
    index: &'index BifrostIndex,
    left: &PackedSeqBatch,
    right: &PackedSeqBatch,
    range: std::ops::Range<usize>,
    strand: Strand,
    options: PseudoalignOptions,
    counts: &mut EcCounts,
    ec_map: &mut EcCountMap,
    pairs: &mut super::core::ScopedEcPairs<'index>,
    mut observe: Option<&mut dyn FnMut(usize) -> bool>,
) {
    let placement = observe.is_some();
    let mut merged = Vec::new();
    let mut count = |a: Option<super::BorrowedReadEc<'index>>,
                     b: Option<super::BorrowedReadEc<'index>>,
                     reuse: Option<&mut super::core::Reuse>| {
        counts.reads_processed = counts.reads_processed.saturating_add(1);
        if a.as_ref().is_some_and(|read| read.read.hard_reject_pair)
            || b.as_ref().is_some_and(|read| read.read.hard_reject_pair)
        {
            return;
        }
        let a = a.as_ref().filter(|read| !read.ec().is_empty());
        let b = b.as_ref().filter(|read| !read.ec().is_empty());
        // `permanent` lists stay where they are and can be told by address.
        let (ec, permanent) = match (a, b) {
            (None, None) => return,
            (Some(read), None) | (None, Some(read)) => {
                (read.ec(), reuse.is_some() && read.borrowed.is_some())
            }
            (Some(a), Some(b)) => match (reuse, a.borrowed, b.borrowed) {
                (Some(_), Some(a), Some(b)) if std::ptr::eq(a, b) => (a, true),
                // Counts the pair that has waited for its result longest.
                (Some(reuse), Some(a), Some(b)) => match reuse.intersect_later(a, b, &mut merged) {
                    Some(Some(list)) => (list, true),
                    Some(None) => (merged.as_slice(), false),
                    None => return,
                },
                _ if std::ptr::eq(a.ec(), b.ec()) => (a.ec(), false),
                _ => {
                    super::intersect_sorted(a.ec(), b.ec(), &mut merged);
                    (merged.as_slice(), false)
                }
            },
        };
        if ec.is_empty() {
            return;
        }
        if let (Some(sample), Some(a), Some(b)) = (observe.as_mut(), a, b)
            && let Some(tr) = super::packed::single(ec)
            && let Some(length) = estimate_fragment_length_for_pair(index, tr, &a.read, &b.read)
            && (length as usize) < super::MAX_FRAG_LEN as usize
            && !sample(length as usize)
        {
            observe = None;
        }
        counts.reads_aligned = counts.reads_aligned.saturating_add(1);
        super::utils::add_ec_count_slice(counts, ec_map, ec, permanent);
    };
    if super::core::try_paired_counting_batch(
        index,
        left,
        right,
        range.clone(),
        strand,
        options,
        placement,
        pairs,
        &mut count,
    ) {
        while let Some(reuse) = pairs.reuse()
            && let Some(list) = reuse.intersect_last(&mut merged)
        {
            let ec = list.unwrap_or(&merged);
            if !ec.is_empty() {
                counts.reads_aligned = counts.reads_aligned.saturating_add(1);
                super::utils::add_ec_count_slice(counts, ec_map, ec, list.is_some());
            }
        }
        return;
    }
    for idx in range {
        if super::reset_all_caches_per_read() {
            super::reset_thread_local_caches();
        }
        // SAFETY: caller proved both batch lengths equal and this range in bounds.
        let a_seq = unsafe { left.seq_unchecked(idx) };
        let b_seq = unsafe { right.seq_unchecked(idx) };
        let a = super::core::ec_for_read_bifrost_counting_borrowed(index, a_seq, strand, options)
            .map(|read| {
                if let Some(mode) = options.strand_specific {
                    read.filter_strand(index, mode, true)
                } else {
                    read
                }
            });
        if a.as_ref().is_some_and(|read| read.read.hard_reject_pair) {
            count(a, None, None);
            continue;
        }
        let b = super::core::ec_for_read_bifrost_counting_borrowed(index, b_seq, strand, options)
            .map(|read| {
                if let Some(mode) = options.strand_specific {
                    read.filter_strand(index, mode, false)
                } else {
                    read
                }
            });
        count(a, b, None);
    }
}

fn pseudoalign_paired_bifrost_inner<R1: ReadSource, R2: ReadSource>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
    mut report: Option<&mut DebugReport>,
    options: PseudoalignOptions,
) -> Result<EcCounts> {
    index.assert_plain_lists();
    let _cache_budget = super::core::MatchCacheBudgetScope::enter(
        options.match_cache_size.allocation(1)?.entries_per_worker(),
    )?;
    let mut ec_list: Vec<Vec<u32>> = Vec::new();
    let mut ec_map: EcCountMap = EcCountMap::default();
    let mut counts: Vec<u32> = Vec::new();
    let mut reads_processed = 0u64;
    let mut reads_aligned = 0u64;
    let mut frag_stats = FragmentLengthStats::new();
    let mut frag_hist = vec![0u32; super::MAX_FRAG_LEN as usize];
    let mut bias = if options.bias {
        Some(BiasCounts::new())
    } else {
        None
    };
    let mut final_trace = PairedFinalTraceWriter::from_env()?;

    loop {
        let r1 = reader1.next_record();
        let r2 = reader2.next_record();
        match (r1, r2) {
            (None, None) => break,
            (Some(_), None) | (None, Some(_)) => {
                return Err(Error::InvalidFormat("paired FASTQ length mismatch".into()));
            }
            (Some(a), Some(b)) => {
                let a = a?;
                let b = b?;
                reads_processed += 1;

                let mut dbg1 = report.as_ref().map(|_| ReadDebugState::default());
                let mut dbg2 = report.as_ref().map(|_| ReadDebugState::default());
                // Once the placement quota is complete, ordinary counting needs
                // the exact EC fold but no hit collection or best-match metadata.
                // Diagnostics, bias and stranded filters retain the complete scan.
                let count_only = options.fragment_length_samples != 0
                    && frag_stats.count() >= options.fragment_length_samples as u64
                    && !super::bias_sampling_pending(bias.as_ref(), options.max_bias)
                    && super::counting_filters_supported(index, options)
                    && report.is_none()
                    && final_trace.is_none();
                let (ec1, ec2) = if count_only {
                    (
                        super::core::ec_for_read_bifrost_counting(index, &a.seq, strand, options),
                        super::core::ec_for_read_bifrost_counting(index, &b.seq, strand, options),
                    )
                } else {
                    (
                        super::ec_for_read_bifrost(index, &a.seq, strand, dbg1.as_mut(), options),
                        super::ec_for_read_bifrost(index, &b.seq, strand, dbg2.as_mut(), options),
                    )
                };

                if ec1.is_none() && ec2.is_none() {
                    if let Some(trace) = final_trace.as_mut() {
                        trace.write(PairedFinalTraceRow {
                            read_id: reads_processed - 1,
                            left: &a,
                            right: &b,
                            merged_ec: None,
                            reason: "no_hits",
                            left_ec: None,
                            right_ec: None,
                        })?;
                    }
                    if let Some(r) = report.as_deref_mut() {
                        let (state, header) = if dbg1
                            .as_ref()
                            .and_then(|s| s.first_no_match_positions.as_ref())
                            .is_some()
                        {
                            (dbg1, &a.header)
                        } else {
                            (dbg2, &b.header)
                        };
                        if let Some(state) = state {
                            let (reason, kmer_pos, min_pos) = super::debug_reason(&state);
                            let (positions, sample_positions) = state
                                .first_no_match_positions
                                .as_ref()
                                .map(|v| (Some(v.2), Some(v.3.clone())))
                                .unwrap_or((None, None));
                            r.record(
                                header,
                                reason,
                                kmer_pos,
                                min_pos,
                                None,
                                None,
                                positions,
                                sample_positions,
                                state.used_revcomp,
                            );
                        }
                    }
                    continue;
                }
                let mut ec1 = ec1;
                let mut ec2 = ec2;
                let settled = mates::settle(
                    index,
                    [&mut ec1, &mut ec2],
                    options,
                    &mut report,
                    [&a.header, &b.header],
                );
                if settled && ec1.is_none() && ec2.is_none() {
                    continue;
                }
                let mut merged = Vec::new();
                let rejected = if !settled {
                    Some("hard_reject_pair")
                } else if !mates::merge(index, [&mut ec1, &mut ec2], options, &mut merged) {
                    Some("intersection_empty")
                } else {
                    None
                };
                if let Some(reason) = rejected {
                    if let Some(trace) = final_trace.as_mut() {
                        trace.write(PairedFinalTraceRow {
                            read_id: reads_processed - 1,
                            left: &a,
                            right: &b,
                            merged_ec: None,
                            reason,
                            left_ec: ec1.as_ref().map(|v| v.ec.as_slice()),
                            right_ec: ec2.as_ref().map(|v| v.ec.as_slice()),
                        })?;
                    }
                    if let Some(r) = report.as_deref_mut() {
                        let mut header = Vec::new();
                        header.extend_from_slice(&a.header);
                        header.extend_from_slice(b"|");
                        header.extend_from_slice(&b.header);
                        r.record(
                            &header,
                            DebugFailReason::IntersectionEmpty,
                            None,
                            None,
                            None,
                            None,
                            None,
                            None,
                            dbg1.as_ref().map(|d| d.used_revcomp).unwrap_or(false)
                                || dbg2.as_ref().map(|d| d.used_revcomp).unwrap_or(false),
                        );
                    }
                    continue;
                }

                let pair = [&ec1, &ec2];
                mates::add_shades(index, pair, &mut merged);
                if (options.fragment_length_samples == 0
                    || frag_stats.count() < options.fragment_length_samples as u64)
                    && let Some(length) = mates::fragment_length(index, pair, &merged)
                {
                    frag_hist[length] = frag_hist[length].saturating_add(1);
                    frag_stats.add(length as f64);
                }
                mates::observe_bias(index, pair, &mut bias, options);

                reads_aligned += 1;
                if let Some(trace) = final_trace.as_mut() {
                    trace.write(PairedFinalTraceRow {
                        read_id: reads_processed - 1,
                        left: &a,
                        right: &b,
                        merged_ec: Some(merged.as_slice()),
                        reason: "ok",
                        left_ec: ec1.as_ref().map(|v| v.ec.as_slice()),
                        right_ec: ec2.as_ref().map(|v| v.ec.as_slice()),
                    })?;
                }
                let ec_id = match ec_map.get(&merged, &ec_list) {
                    Some(id) => id,
                    None => {
                        let id = ec_list.len();
                        ec_map.insert(&merged, id);
                        ec_list.push(merged.clone());
                        counts.push(0);
                        id
                    }
                };
                counts[ec_id] += 1;
            }
        }
    }

    Ok(EcCounts {
        ec_list,
        counts,
        reads_processed,
        reads_aligned,
        bias,
        fragment_length_stats: (frag_stats.count() > 0).then_some(frag_stats),
        fragment_length_hist: (frag_stats.count() > 0).then_some(frag_hist),
    })
}

pub(super) fn estimate_fragment_length_for_pair(
    index: &BifrostIndex,
    tr: u32,
    left: &super::ReadEc,
    right: &super::ReadEc,
) -> Option<i64> {
    let left_match = left.best_match?;
    let right_match = right.best_match?;
    if left_match.unitig_id != right_match.unitig_id {
        return None;
    }
    let block_left = index
        .flat_ec
        .block_index_for_position(left_match.unitig_id, left_match.unitig_pos)?;
    let block_right = index
        .flat_ec
        .block_index_for_position(right_match.unitig_id, right_match.unitig_pos)?;
    if block_left != block_right {
        return None;
    }
    let (_, ub_left) = index
        .flat_ec
        .block_bounds(left_match.unitig_id, block_left)?;
    let (_, ub_right) = index
        .flat_ec
        .block_bounds(right_match.unitig_id, block_right)?;
    if ub_left != ub_right {
        return None;
    }
    if left_match.used_revcomp == right_match.used_revcomp {
        return None;
    }
    let list = index.flat_ec.ec(left_match.unitig_id, block_left);
    if !super::packed::contains(list, tr) {
        return None;
    }
    let k = index.k as i64;
    let p1 = if left_match.used_revcomp {
        left_match.unitig_pos as i64 + k + left_match.read_pos as i64
    } else {
        left_match.unitig_pos as i64 - left_match.read_pos as i64
    };
    let p2 = if right_match.used_revcomp {
        right_match.unitig_pos as i64 + k + right_match.read_pos as i64
    } else {
        right_match.unitig_pos as i64 - right_match.read_pos as i64
    };
    let frag_len = (p1 - p2).abs();
    if frag_len > 0 && frag_len < super::MAX_FRAG_LEN {
        return Some(frag_len);
    }
    None
}

fn ec_for_read_naive(index: &KmerEcIndex, seq: &[u8]) -> Option<Vec<u32>> {
    if seq.len() < index.k {
        return None;
    }
    let mut current: Vec<u32> = Vec::new();
    let mut next: Vec<u32> = Vec::new();
    let mut has_hit = false;
    for pos in 0..=seq.len() - index.k {
        if let Some((fwd, rev)) = super::encode_kmer_pair(&seq[pos..pos + index.k])
            && let Some(ec) = super::lookup_ec(index, fwd).or_else(|| super::lookup_ec(index, rev))
        {
            if !has_hit {
                current.extend_from_slice(ec);
                has_hit = true;
            } else {
                next.clear();
                super::intersect_sorted(&current, ec, &mut next);
                std::mem::swap(&mut current, &mut next);
                if current.is_empty() {
                    break;
                }
            }
        }
    }
    if !has_hit || current.is_empty() {
        return None;
    }
    if let Some(onlist) = index.onlist.as_deref() {
        current.retain(|&t| (t as usize) < onlist.len() && onlist[t as usize]);
    }
    if current.is_empty() {
        None
    } else {
        Some(current)
    }
}
