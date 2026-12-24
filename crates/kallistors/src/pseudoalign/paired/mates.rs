//! Rules for the two mates of a pair, whatever maps and counts them.

use super::estimate_fragment_length_for_pair;
use crate::bias::BiasCounts;
use crate::pseudoalign::{self as mapping, BifrostIndex, DebugReport, PseudoalignOptions, ReadEc};

/// Apply the strand filter and drop mates without transcripts, which leave
/// the class to the other mate. Contradictory evidence in one mate rejects the
/// pair: then the answer is `false`.
pub(in crate::pseudoalign) fn settle(
    index: &BifrostIndex,
    mut mates: [&mut Option<ReadEc>; 2],
    options: PseudoalignOptions,
    report: &mut Option<&mut DebugReport>,
    headers: [&[u8]; 2],
) -> bool {
    if let Some(mode) = options.strand_specific {
        let comprehensive = options.do_union || options.no_jump || index.use_shade;
        for (at, (mate, header)) in mates.iter_mut().zip(headers).enumerate() {
            if let Some(read) = mate.as_mut()
                && let Some(filtered) = mapping::apply_strand_filter(
                    index,
                    read,
                    mode,
                    at == 0,
                    comprehensive,
                    report,
                    header,
                )
            {
                read.hard_reject_pair |= filtered.is_empty();
                read.ec = filtered;
            }
        }
    }
    for mate in &mut mates {
        mate.take_if(|read| read.ec.is_empty() && !read.hard_reject_pair);
    }
    !mates
        .iter()
        .any(|mate| mate.as_ref().is_some_and(|read| read.hard_reject_pair))
}

/// The class both mates agree on, before shades are added. Returns whether
/// it has any transcripts.
pub(super) fn merge(
    index: &BifrostIndex,
    mates: [&mut Option<ReadEc>; 2],
    options: PseudoalignOptions,
    merged: &mut Vec<u32>,
) -> bool {
    let [left, right] = mates;
    if index.use_shade && options.do_union {
        for read in [&mut *left, &mut *right].into_iter().flatten() {
            mapping::filter_shades_in_place(&mut read.ec, &index.shade_sequences);
        }
    }
    merged.clear();
    match (&*left, &*right) {
        (None, None) => {}
        (Some(read), None) | (None, Some(read)) => merged.extend_from_slice(&read.ec),
        (Some(left), Some(right)) => mapping::intersect_sorted(&left.ec, &right.ec, merged),
    }
    if options.dfk_onlist
        && [left, right]
            .into_iter()
            .flatten()
            .any(|read| read.had_offlist)
        && !merged.is_empty()
        && let Some(onlist) = index.onlist.as_deref()
    {
        let dummy = onlist.len() as u32;
        if merged.last().copied() != Some(dummy) {
            merged.push(dummy);
        }
    }
    !merged.is_empty()
}

/// Add the shades that either mate met and whose color is in the class.
pub(super) fn add_shades(index: &BifrostIndex, mates: [&Option<ReadEc>; 2], merged: &mut Vec<u32>) {
    if !index.use_shade {
        return;
    }
    let mut shades = Vec::new();
    for read in mates.into_iter().flatten() {
        mapping::merge_sorted_unique_vec(&mut shades, &read.shade_union);
    }
    if shades.is_empty() {
        return;
    }
    for shade in shades {
        let color = index.shade_to_color.get(shade as usize).copied().flatten();
        if color.is_some_and(|color| merged.binary_search(&color).is_ok()) {
            merged.push(shade);
        }
    }
    merged.sort_unstable();
    merged.dedup();
}

/// The fragment length of a pair that belongs to a single transcript.
pub(super) fn fragment_length(
    index: &BifrostIndex,
    mates: [&Option<ReadEc>; 2],
    merged: &[u32],
) -> Option<usize> {
    let &[transcript] = merged else {
        return None;
    };
    let shade = index.shade_sequences.get(transcript as usize);
    if shade.copied().unwrap_or(false) {
        return None;
    }
    let [Some(left), Some(right)] = mates else {
        return None;
    };
    let length = estimate_fragment_length_for_pair(index, transcript, left, right)?;
    usize::try_from(length)
        .ok()
        .filter(|&length| length < mapping::MAX_FRAG_LEN as usize)
}

/// Record the first bases of a counted pair until enough are known.
pub(super) fn observe_bias(
    index: &BifrostIndex,
    mates: [&Option<ReadEc>; 2],
    counts: &mut Option<BiasCounts>,
    options: PseudoalignOptions,
) {
    if let Some(counts) = counts
        && counts.total < options.max_bias as u64
        && let Some(best) = mates.into_iter().flatten().find_map(|read| read.best_match)
        && let Some(hexamer) = mapping::bias_hexamer_for_match(index, best)
    {
        counts.record(hexamer);
    }
}
