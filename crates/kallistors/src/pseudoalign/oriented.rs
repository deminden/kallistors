//! Class counts for both library orientations from one mapping pass.
//!
//! A run with `StrandSpecific::FR` drops, from the class of every mate, the
//! transcripts that lie on the wrong strand, and rejects a fragment when a
//! mate keeps none; `RF` keeps the others. A fragment can pass both, with a
//! different class each time: reads from two overlapping genes on opposite
//! strands do. The counts here equal those of two such runs. Most fragments
//! pass one of them with an unchanged class and are counted once, in a tally
//! of their own; the tallies are added up when the workers are merged.

use std::borrow::Cow;
use std::sync::Arc;

use super::core::{OrientedRead, Reuse, Sides};
use super::utils::{EcCountMap, SharedEcPool, add_ec_count_slice};
use super::{BifrostIndex, EcCounts, PseudoalignOptions, StrandSpecific};
use crate::{Error, Result};

/// Class counts of a run in each library orientation.
///
/// `forward` and `reverse` have one entry for every class of the run's
/// `EcCounts`, followed by one for every class in `extra_classes`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct OrientationCounts {
    /// Classes without fragments in the run's own counts.
    pub extra_classes: Vec<Vec<u32>>,
    /// Fragments that `StrandSpecific::FR` keeps, by class.
    pub forward: Vec<u32>,
    /// Fragments that `StrandSpecific::RF` keeps, by class.
    pub reverse: Vec<u32>,
    /// Fragments without a filter, by class.
    pub unstranded: Vec<u32>,
}

impl OrientationCounts {
    /// Fragments pseudoaligned in forward and in reverse orientation.
    pub fn aligned(&self) -> [u64; 2] {
        [&self.forward, &self.reverse].map(|counts| counts.iter().map(|&n| u64::from(n)).sum())
    }

    /// Fragments of each group in forward and in reverse orientation, from
    /// classes with transcripts of one group only. `groups` holds the group
    /// of every transcript, below `len`; `mapped` is from the same run.
    ///
    /// # Panics
    /// If a transcript has no group or a group is not below `len`.
    pub fn unique_to_groups(&self, mapped: &EcCounts, groups: &[u32], len: usize) -> [Vec<u64>; 2] {
        let mut unique = [vec![0; len], vec![0; len]];
        let classes = mapped.ec_list.iter().chain(&self.extra_classes);
        for ((class, &forward), &reverse) in classes.zip(&self.forward).zip(&self.reverse) {
            let mut of = class.iter().map(|&transcript| groups[transcript as usize]);
            let Some(group) = of.next() else { continue };
            if (forward, reverse) != (0, 0) && of.all(|other| other == group) {
                unique[0][group as usize] += u64::from(forward);
                unique[1][group as usize] += u64::from(reverse);
            }
        }
        unique
    }
}

/// Reject what the orientation of a fragment is not defined for.
pub(super) fn check(index: &BifrostIndex, options: PseudoalignOptions) -> Result<()> {
    let supported = !options.bias
        && !index.use_shade
        && super::counting_filters_supported(
            index,
            PseudoalignOptions {
                strand_specific: Some(StrandSpecific::FR),
                ..options
            },
        )
        && super::core::paired_counting_batch_supported(index, options);
    if !supported {
        return Err(Error::UnsupportedFeature(
            "orientation counts do not support these mapping options".into(),
        ));
    }
    if !index.has_strand_annotations() && !index.flat_ec.has_strands() {
        return Err(Error::UnsupportedFeature(
            "orientation counts need an index loaded with strand annotations".into(),
        ));
    }
    Ok(())
}

/// Tallies of a worker, by what happened to the class of a fragment.
const FORWARD: usize = 0;
const REVERSE: usize = 1;
/// The class without a strand filter, of fragments in none of the above.
const OTHER: usize = 2;
/// What a filter left of the class of such a fragment.
const FORWARD_PART: usize = 3;
const REVERSE_PART: usize = 4;
const TALLIES: usize = 5;

pub(super) type FinishedTallies = [(Vec<u32>, Vec<u32>); TALLIES];

pub(super) struct Tallies {
    maps: [EcCountMap; TALLIES],
    /// Never filled: the maps keep their counts themselves.
    counts: EcCounts,
    merged: Vec<u32>,
    parts: [Vec<u32>; 2],
}

/// What a strand filter does to a fragment.
enum Fragment {
    Whole(usize),
    Neither,
    /// `Tallies::parts`, of which one can be empty.
    Parts,
}

impl Tallies {
    pub(super) fn new(pool: &Arc<SharedEcPool>) -> Self {
        Self {
            maps: std::array::from_fn(|_| EcCountMap::shared(Arc::clone(pool))),
            counts: EcCounts::new(false),
            merged: Vec::new(),
            parts: Default::default(),
        }
    }

    fn add(&mut self, tally: usize, class: &[u32], permanent: bool) {
        add_ec_count_slice(&mut self.counts, &mut self.maps[tally], class, permanent);
    }

    /// Count a fragment. Returns whether the run itself counts it, that is
    /// with the strand filter `mode`, and shows `observe` its class then.
    pub(super) fn count<'index, const MATES: usize>(
        &mut self,
        mates: [Option<OrientedRead<'index>>; MATES],
        reuse: Option<&mut Reuse>,
        mode: Option<StrandSpecific>,
        mut observe: impl FnMut(&[u32], &[Option<OrientedRead<'index>>; MATES]),
    ) -> bool {
        if mates.iter().flatten().any(|mate| mate.read.rejected()) {
            return false;
        }
        let mut found = mates
            .iter()
            .flatten()
            .filter(|mate| !mate.read.ec().is_empty());
        let (Some(a), b) = (found.next(), found.next()) else {
            return false;
        };
        let mut merged = std::mem::take(&mut self.merged);
        let (class, permanent) = match b {
            None => (a.read.ec(), reuse.is_some() && a.read.borrowed.is_some()),
            Some(b) => match (reuse, a.read.borrowed, b.read.borrowed) {
                (Some(reuse), Some(a), Some(b)) => match reuse.intersect(a, b, &mut merged) {
                    Some(list) => (list, true),
                    None => (merged.as_slice(), false),
                },
                _ if std::ptr::eq(a.read.ec(), b.read.ec()) => (a.read.ec(), false),
                _ => {
                    super::intersect_sorted(a.read.ec(), b.read.ec(), &mut merged);
                    (merged.as_slice(), false)
                }
            },
        };
        let mut counted = false;
        if !class.is_empty() {
            let fragment = self.split(class, a, b);
            match fragment {
                Fragment::Whole(side) => self.add(side, class, permanent),
                Fragment::Neither | Fragment::Parts => self.add(OTHER, class, permanent),
            }
            let parts = std::mem::take(&mut self.parts);
            if matches!(fragment, Fragment::Parts) {
                for (part, tally) in parts.iter().zip([FORWARD_PART, REVERSE_PART]) {
                    if !part.is_empty() {
                        self.add(tally, part, false);
                    }
                }
            }
            let wanted = mode.map(|mode| match mode {
                StrandSpecific::FR => FORWARD,
                StrandSpecific::RF => REVERSE,
            });
            let own = match (wanted, fragment) {
                (None, _) => class,
                (Some(side), Fragment::Whole(whole)) if side == whole => class,
                (Some(side), Fragment::Parts) => &parts[side],
                _ => &[],
            };
            counted = !own.is_empty();
            if counted {
                observe(own, &mates);
            }
            self.parts = parts;
        }
        self.merged = merged;
        counted
    }

    fn split(
        &mut self,
        class: &[u32],
        a: &OrientedRead<'_>,
        b: Option<&OrientedRead<'_>>,
    ) -> Fragment {
        // A filter's class for one mate; `None` stands for the whole class.
        fn kept<'a>(sides: &'a Sides<'_>, side: usize) -> Option<&'a [u32]> {
            match sides {
                Sides::Forward if side == FORWARD => None,
                Sides::Reverse if side == REVERSE => None,
                Sides::Parts(parts) => Some(&parts[side]),
                _ => Some(&[]),
            }
        }
        match (&a.sides, b.map(|b| &b.sides)) {
            (Sides::Forward, None | Some(Sides::Forward)) => return Fragment::Whole(FORWARD),
            (Sides::Reverse, None | Some(Sides::Reverse)) => return Fragment::Whole(REVERSE),
            (Sides::Forward, Some(Sides::Reverse)) | (Sides::Reverse, Some(Sides::Forward)) => {
                return Fragment::Neither;
            }
            _ => {}
        }
        for (side, part) in self.parts.iter_mut().enumerate() {
            part.clear();
            let of_a = kept(&a.sides, side).unwrap_or(a.read.ec());
            match b {
                None => part.extend_from_slice(of_a),
                Some(b) => {
                    let of_b = kept(&b.sides, side).unwrap_or(b.read.ec());
                    if !of_a.is_empty() && !of_b.is_empty() {
                        super::intersect_sorted(of_a, of_b, part);
                    }
                }
            }
        }
        match &self.parts {
            [forward, reverse] if reverse.is_empty() && forward == class => {
                Fragment::Whole(FORWARD)
            }
            [forward, reverse] if forward.is_empty() && reverse == class => {
                Fragment::Whole(REVERSE)
            }
            [forward, reverse] if forward.is_empty() && reverse.is_empty() => Fragment::Neither,
            _ => Fragment::Parts,
        }
    }

    pub(super) fn finish(self) -> FinishedTallies {
        self.maps.map(|map| {
            let mut counts = EcCounts::new(false);
            let ids = map.finish_shared(&mut counts);
            (ids, counts.counts)
        })
    }
}

/// Add up the tallies of all workers, and give `target` the classes that a
/// run with the strand filter `mode` counts.
pub(super) fn merge(
    target: &mut EcCounts,
    workers: Vec<FinishedTallies>,
    mode: Option<StrandSpecific>,
    pool: &SharedEcPool,
    threads: usize,
) -> OrientationCounts {
    let mut sets: [Vec<_>; TALLIES] = Default::default();
    for worker in workers {
        for (set, tally) in sets.iter_mut().zip(worker) {
            set.push(tally);
        }
    }
    let (classes, tallies) = pool.merge_sets(&sets, threads);
    let sum = |of: &[usize], class: usize| {
        of.iter().fold(0u32, |sum, &tally| {
            sum.saturating_add(tallies[tally][class])
        })
    };
    let own: &[usize] = match mode {
        None => &[FORWARD, REVERSE, OTHER],
        Some(StrandSpecific::FR) => &[FORWARD, FORWARD_PART],
        Some(StrandSpecific::RF) => &[REVERSE, REVERSE_PART],
    };
    let mut result = OrientationCounts::default();
    let mut extra = Vec::new();
    for (at, class) in classes.into_iter().enumerate() {
        let count = sum(own, at);
        let sides = (
            sum(&[FORWARD, FORWARD_PART], at),
            sum(&[REVERSE, REVERSE_PART], at),
        );
        let all = sum(&[FORWARD, REVERSE, OTHER], at);
        if count != 0 {
            target.ec_list.push(class);
            target.counts.push(count);
            result.forward.push(sides.0);
            result.reverse.push(sides.1);
            result.unstranded.push(all);
        } else if sides != (0, 0) || all != 0 {
            result.extra_classes.push(class);
            extra.push((sides, all));
        }
    }
    result
        .forward
        .extend(extra.iter().map(|(sides, _)| sides.0));
    result
        .reverse
        .extend(extra.iter().map(|(sides, _)| sides.1));
    result.unstranded.extend(extra.iter().map(|(_, all)| all));
    result
}

/// What the strand filters leave of a mate's class.
pub(super) fn sides<'index>(
    index: &BifrostIndex,
    read: &super::BorrowedReadEc<'index>,
    first: bool,
) -> Sides<'index> {
    let hit = read.read.first_hit.as_ref();
    if let Some(hit) = hit
        && let Some((members, strands)) = index.flat_ec.strand_block(hit.unitig_id, hit.block_idx)
        && let Some(sense) = strands.uniform(members.len())
    {
        return if ((!hit.used_revcomp) == (sense == 1)) == first {
            Sides::Forward
        } else {
            Sides::Reverse
        };
    }
    let part = |mode| {
        let class = match read.borrowed {
            Some(class) => Cow::Borrowed(class),
            None => Cow::Owned(read.read.ec.clone()),
        };
        match hit {
            Some(hit) => super::core::filter_ec_by_strand_cow(index, class, hit, mode, first),
            None => class,
        }
    };
    let parts = [part(StrandSpecific::FR), part(StrandSpecific::RF)];
    let class = read.ec();
    match &parts {
        [forward, reverse] if reverse.is_empty() && **forward == *class => Sides::Forward,
        [forward, reverse] if forward.is_empty() && **reverse == *class => Sides::Reverse,
        _ => Sides::Parts(Box::new(parts)),
    }
}

#[cfg(test)]
mod tests;
