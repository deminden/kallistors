//! Rows of a large component that need no update for a while.
//!
//! A large component runs until its slowest transcript has converged, often a
//! few that fade away over a thousand rounds. By then the denominators of most
//! rows are constant, and with them what the rows contribute. Two consecutive
//! rounds are compared from time to time. Rows whose denominators hardly
//! differ are settled: their contributions are kept until the next comparison,
//! and only the others are computed in every round. The same holds for groups
//! of transcripts that hardly differ and have no moving rows.
//!
//! Rows settle in each lane on its own, so that a sample does not depend on
//! the samples beside it: a row that moves in one lane only has its count
//! there, and adds to the settled contributions in the others.

use super::lanes::{Lanes, Mask, Real, any, gather, share};
use super::*;

/// Edges of the smallest component that this pays for.
pub(super) const EDGES: usize = 1000;
/// First comparison, and rounds between comparisons.
const FIRST: usize = 100;
const PERIOD: usize = 32;
/// Complete rounds before a comparison. They catch up with what settled
/// rows left out, which must not pass for movement.
const BEFORE: usize = 4;
/// Relative change of a denominator in one round that keeps a row moving. In
/// a period, a settled one changes by a third of a percent at most. Samples
/// stop when no transcript changes by more than one percent in one round.
const MOVES: Real = 1e-4;

/// What a round of a large component computes.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Round {
    /// All rows.
    Complete,
    /// All rows, and then which of them are settled.
    Compared,
    /// The moving rows.
    Partial,
    /// All rows for the last update of samples that have converged. The other
    /// samples wait.
    Last,
}

/// Which rows and transcripts of a component are settled, and when to look
/// again.
pub(super) struct Settling<const K: usize> {
    pub(super) round: Round,
    /// Rounds since the samples started, without those of `Round::Last`.
    pub(super) age: usize,
    /// When to compare rounds again.
    compare_at: usize,
    /// The moving rows of each unit.
    pub(super) moving: Vec<Moving<K>>,
    /// For each region, the units with moving patterns in it and the first.
    pub(super) moving_regions: Vec<Vec<(u32, u32)>>,
    /// Groups of transcripts of each region that are not settled.
    pub(super) groups: Vec<Vec<(u16, Mask<K>)>>,
    /// What the settled rows add to each transcript.
    pub(super) settled: Vec<Lanes<K>>,
    /// `x` before the round that is compared.
    pub(super) before: Vec<Lanes<K>>,
}

impl<const K: usize> Settling<K> {
    pub(super) fn new() -> Self {
        Self {
            round: Round::Complete,
            age: 0,
            compare_at: FIRST,
            moving: Vec::new(),
            moving_regions: Vec::new(),
            groups: Vec::new(),
            settled: Vec::new(),
            before: Vec::new(),
        }
    }

    /// Lanes `from`, those without a sample as lanes that never move.
    pub(super) fn narrow<const H: usize>(self, from: [Option<usize>; H]) -> Settling<H> {
        let mask = |m: Mask<K>| from.map(|k| k.map_or(0, |k| m[k]));
        let groups = self.groups.iter();
        Settling {
            round: self.round,
            age: self.age,
            compare_at: self.compare_at,
            moving: self.moving.into_iter().map(|m| m.narrow(from)).collect(),
            moving_regions: self.moving_regions,
            groups: groups
                .map(|region| region.iter().map(|&(g, m)| (g, mask(m))).collect())
                .collect(),
            settled: (self.settled.iter())
                .map(|x| from.map(|k| k.map_or(0.0, |k| x[k])))
                .collect(),
            before: Vec::new(),
        }
    }

    /// Choose what the next round computes; `last` tells whether a sample has
    /// converged.
    pub(super) fn schedule(&mut self, component: &Component, last: bool) {
        self.round = if last {
            Round::Last
        } else if self.age >= self.compare_at {
            self.moving
                .resize_with(component.units.len(), Default::default);
            self.groups.resize(component.region_units.len(), Vec::new());
            self.settled.resize(component.targets.len(), [0.0; K]);
            self.before.resize(component.targets.len(), [0.0; K]);
            Round::Compared
        } else if self.compare_at > FIRST && self.age + BEFORE < self.compare_at {
            Round::Partial
        } else {
            Round::Complete
        };
    }

    /// After `moving` was found in the current round.
    pub(super) fn sorted(&mut self, component: &Component) {
        self.compare_at = self.age + 1 + PERIOD;
        if component.parallel {
            let units = self.moving.iter().map(|m| &m.unit);
            self.moving_regions = region_units(units, component.region_units.len());
        }
    }
}

/// Buffers for the comparison of two rounds.
#[derive(Default)]
pub(super) struct Comparison<const K: usize> {
    old: Vec<Lanes<K>>,
    new: Vec<Lanes<K>>,
    /// Lanes in which a row with each pattern moves.
    lanes: Vec<Mask<K>>,
    /// Number of each pattern among those of moving rows.
    number: Vec<u16>,
}

/// The rows of a unit that are not settled.
#[derive(Default)]
pub(super) struct Moving<const K: usize> {
    pub(super) unit: Unit,
    /// Reads of each row in the lanes where it moves.
    pub(super) counts: Vec<[u32; K]>,
    pub(super) scales: Vec<Lanes<K>>,
    /// Lanes in which a row with each pattern moves.
    pub(super) lanes: Vec<Mask<K>>,
    /// Scales that the settled rows add to each pattern of the whole unit.
    pub(super) settled: Vec<Lanes<K>>,
}

impl<const K: usize> Moving<K> {
    fn narrow<const H: usize>(self, from: [Option<usize>; H]) -> Moving<H> {
        Moving {
            counts: (self.counts.iter())
                .map(|n| from.map(|k| k.map_or(0, |k| n[k])))
                .collect(),
            scales: vec![[0.0; H]; self.unit.patterns.len()],
            unit: self.unit,
            lanes: Vec::new(),
            settled: Vec::new(),
        }
    }

    /// Sort the rows by comparing `x` before and after a round.
    pub(super) fn select(
        &mut self,
        unit: &Unit,
        counts: &[[u32; K]],
        before: &[Lanes<K>],
        after: &[Lanes<K>],
        comparison: &mut Comparison<K>,
    ) {
        let Comparison {
            old,
            new,
            lanes,
            number,
        } = comparison;
        gather(&unit.patterns, before, old);
        gather(&unit.patterns, after, new);
        let moving = &mut self.unit;
        moving.patterns.clear();
        moving.refs.clear();
        moving.runs.clear();
        self.counts.clear();
        self.settled.clear();
        self.settled.resize(unit.patterns.len(), [0.0; K]);
        lanes.clear();
        lanes.resize(unit.patterns.len(), [0; K]);
        let mut refs = unit.refs.as_slice();
        let mut each = counts.iter();
        for &(length, rows) in &unit.runs {
            let (run, rest) = refs.split_at(length as usize * rows as usize);
            refs = rest;
            let before = self.counts.len();
            for (row, count) in run.chunks_exact(length as usize).zip(&mut each) {
                let (mut was, mut is) = ([0.0; K], [0.0; K]);
                for &r in row {
                    let (old, new) = (&old[r as usize], &new[r as usize]);
                    for k in 0..K {
                        was[k] += old[k];
                        is[k] += new[k];
                    }
                }
                let mut moves = [0; K];
                for k in 0..K {
                    // A lane that was emptied has no mass.
                    let moved = (is[k] - was[k]).abs() > MOVES * is[k];
                    let moved = (count[k] > 0) & (is[k] > 0.0) & moved;
                    moves[k] = u32::from(moved).wrapping_neg();
                }
                let mut rests = [0.0; K];
                for k in 0..K {
                    rests[k] = share(count[k] & !moves[k], is[k]);
                }
                for &r in row {
                    let settled = &mut self.settled[r as usize];
                    for k in 0..K {
                        settled[k] += rests[k];
                    }
                }
                if any(&moves) {
                    let mut moving_count = *count;
                    for k in 0..K {
                        moving_count[k] &= moves[k];
                    }
                    self.counts.push(moving_count);
                    moving.refs.extend_from_slice(row);
                    for &r in row {
                        unite(&mut lanes[r as usize], &moves);
                    }
                }
            }
            let rows = self.counts.len() - before;
            if rows > 0 {
                moving.runs.push((length, rows as u32));
            }
        }
        // The patterns keep their order, by region and size.
        number.clear();
        number.resize(lanes.len(), 0);
        self.lanes.clear();
        for ((number, &pattern), lanes) in number.iter_mut().zip(&unit.patterns).zip(&*lanes) {
            if any(lanes) {
                *number = moving.patterns.len() as u16;
                moving.patterns.push(pattern);
                self.lanes.push(*lanes);
            }
        }
        moving
            .refs
            .iter_mut()
            .for_each(|r| *r = number[*r as usize]);
        self.scales.clear();
        self.scales.resize(moving.patterns.len(), [0.0; K]);
    }
}

pub(super) fn unite<const K: usize>(all: &mut Mask<K>, more: &Mask<K>) {
    for k in 0..K {
        all[k] |= more[k];
    }
}

/// Groups of a region's transcripts that have moving rows or move themselves.
/// `rows` tells the first for each group.
pub(super) fn moving_groups<const K: usize>(
    rows: &[Mask<K>; REGION],
    before: &[Lanes<K>],
    after: &[Lanes<K>],
    inverse: &[f64],
    moving: &mut Vec<(u16, Mask<K>)>,
) {
    moving.clear();
    let groups = before.chunks(SPAN).zip(after.chunks(SPAN));
    for (group, ((before, after), inverse)) in groups.zip(inverse.chunks(SPAN)).enumerate() {
        let mut moves = rows[group];
        for ((was, is), &inverse) in before.iter().zip(after).zip(inverse) {
            // A transcript that fades away and will end as zero can wait.
            let tiny = (ALPHA_LIMIT / 10.0 * inverse) as Real;
            for k in 0..K {
                let change = is[k] - was[k];
                let moved = (change.abs() > MOVES * is[k]) & ((is[k] > tiny) | (change > 0.0));
                moves[k] |= u32::from(moved).wrapping_neg();
            }
        }
        if any(&moves) {
            moving.push((group as u16, moves));
        }
    }
}
