//! Rows of a large component that need no update for a while.
//!
//! A large component runs until its slowest transcript has converged, often a
//! few that fade away over a thousand rounds. By then the denominators of most
//! rows are constant, and with them what the rows contribute. Two consecutive
//! rounds are compared from time to time. Rows whose denominators hardly
//! differ are settled: their contributions are kept until the next comparison,
//! and only the others are computed in every round. The same holds for groups
//! of transcripts that hardly differ and have no moving rows.

use super::lanes::{Lanes, Real, gather};
use super::*;

/// Edges of the smallest component that this pays for.
pub(super) const EDGES: usize = 1000;
/// First comparison, and rounds between comparisons.
pub(super) const FIRST: usize = 100;
pub(super) const PERIOD: usize = 32;
/// Complete rounds before a comparison. They catch up with what settled
/// rows left out, which must not pass for movement.
pub(super) const BEFORE: usize = 2;
/// Relative change of a denominator in one round that keeps a row moving. In
/// a period, a settled one changes by a third of a percent at most. Samples
/// stop when no transcript changes by more than one percent in one round.
const MOVES: Real = 1e-4;

/// The rows of a unit that are not settled.
#[derive(Default)]
pub(super) struct Moving<const K: usize> {
    pub(super) unit: Unit,
    pub(super) counts: Vec<[u32; K]>,
    pub(super) scales: Vec<Lanes<K>>,
    /// Scales that the settled rows add to each pattern of the whole unit.
    pub(super) settled: Vec<Lanes<K>>,
}

impl<const K: usize> Moving<K> {
    /// Sort the rows by comparing `x` before and after a round.
    pub(super) fn select(
        &mut self,
        unit: &Unit,
        counts: &[[u32; K]],
        before: &[Lanes<K>],
        after: &[Lanes<K>],
    ) {
        let (mut old, mut new) = (Vec::new(), Vec::new());
        gather(&unit.patterns, before, &mut old);
        gather(&unit.patterns, after, &mut new);
        let moving = &mut self.unit;
        moving.patterns.clear();
        moving.refs.clear();
        moving.runs.clear();
        self.counts.clear();
        self.settled.clear();
        self.settled.resize(unit.patterns.len(), [0.0; K]);
        // Number of each pattern among those of moving rows.
        let mut number = vec![0u32; unit.patterns.len()];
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
                let mut moves = false;
                for k in 0..K {
                    let moved = (is[k] - was[k]).abs() > MOVES * is[k];
                    // A lane that was emptied has no mass.
                    moves |= (count[k] > 0) & (is[k] > 0.0) & moved;
                }
                if moves {
                    self.counts.push(*count);
                    moving.refs.extend_from_slice(row);
                    row.iter().for_each(|&r| number[r as usize] = 1);
                    continue;
                }
                for &r in row {
                    let settled = &mut self.settled[r as usize];
                    for k in 0..K {
                        settled[k] += if is[k] > 0.0 {
                            count[k] as Real / is[k]
                        } else {
                            0.0
                        };
                    }
                }
            }
            let rows = self.counts.len() - before;
            if rows > 0 {
                moving.runs.push((length, rows as u32));
            }
        }
        // The patterns keep their order, by region and size.
        for (number, &pattern) in number.iter_mut().zip(&unit.patterns) {
            if *number > 0 {
                *number = moving.patterns.len() as u32;
                moving.patterns.push(pattern);
            }
        }
        moving
            .refs
            .iter_mut()
            .for_each(|r| *r = number[*r as usize] as u16);
        self.scales.clear();
        self.scales.resize(moving.patterns.len(), [0.0; K]);
    }
}

/// Ranges of a region's transcripts that have moving rows or move themselves.
/// `rows` tells the first for each group.
pub(super) fn moving_ranges<const K: usize>(
    rows: &[bool; REGION],
    before: &[Lanes<K>],
    after: &[Lanes<K>],
    inverse: &[f64],
    ranges: &mut Vec<(u16, u16)>,
) {
    ranges.clear();
    let groups = before.chunks(SPAN).zip(after.chunks(SPAN));
    for (group, ((before, after), inverse)) in groups.zip(inverse.chunks(SPAN)).enumerate() {
        let mut moves = rows[group];
        for ((was, is), &inverse) in before.iter().zip(after).zip(inverse) {
            // A transcript that fades away and will end as zero can wait.
            let tiny = (ALPHA_LIMIT / 10.0 * inverse) as Real;
            for k in 0..K {
                let change = is[k] - was[k];
                moves |= (change.abs() > MOVES * is[k]) & ((is[k] > tiny) | (change > 0.0));
            }
        }
        if !moves {
            continue;
        }
        let (start, end) = (group * SPAN, group * SPAN + after.len());
        match ranges.last_mut() {
            Some((_, last)) if *last as usize == start => *last = end as u16,
            _ => ranges.push((start as u16, end as u16)),
        }
    }
}

/// For each region, the units with patterns in it and the first of those.
pub(super) fn regions<'a>(
    units: impl Iterator<Item = &'a Unit>,
    region_units: &mut Vec<Vec<(u32, u32)>>,
    regions: usize,
) {
    region_units.resize(regions, Vec::new());
    region_units.iter_mut().for_each(Vec::clear);
    for (u, unit) in units.enumerate() {
        let mut at = 0;
        while let Some(&p) = unit.patterns.get(at) {
            let region = (p >> 8) as usize / REGION;
            region_units[region].push((u as u32, at as u32));
            let end = (((region + 1) * REGION) as u32) << 8;
            at += unit.patterns[at..].partition_point(|&p| p < end);
        }
    }
}
