//! Rows of a component, packed into units that share patterns.

use super::super::EcCountsInput;
use super::kernel;
use super::{Group, REGION, SPAN};

/// Consecutive rows of a component and the patterns they share.
#[derive(Default)]
pub(super) struct Unit {
    /// `group << 8 | members` for each distinct pattern, ascending.
    pub(super) patterns: Vec<u32>,
    /// Scale collected by each pattern in the current round.
    pub(super) scales: Vec<f64>,
    /// Rows are stored by length, so that the row loops never mispredict their
    /// end: `(patterns per row, rows)` for each run of equal lengths.
    pub(super) runs: Vec<(u32, u32)>,
    /// Index into `patterns` for every member of every row.
    pub(super) refs: Vec<u16>,
    pub(super) counts: Vec<u32>,
    /// Where each stored row stands in the unit's sorted rows.
    pub(super) order: Vec<u32>,
}

/// Plain rows, only materialized while a component is (re)built.
pub(super) struct Rows {
    pub(super) offsets: Vec<u32>,
    pub(super) ids: Vec<u32>,
    pub(super) counts: Vec<f64>,
}

/// Rows to pack: transcripts ascending, component-local.
pub(super) trait RowSource: Sync {
    fn len(&self) -> usize;
    /// Members of all rows before `row`.
    fn edges_before(&self, row: usize) -> usize;
    fn members(&self, row: usize) -> impl Iterator<Item = u32>;
    fn count(&self, row: usize) -> f64;
}

impl RowSource for Rows {
    fn len(&self) -> usize {
        self.counts.len()
    }
    fn edges_before(&self, row: usize) -> usize {
        self.offsets[row] as usize
    }
    fn members(&self, row: usize) -> impl Iterator<Item = u32> {
        let ids = self.offsets[row] as usize..self.offsets[row + 1] as usize;
        self.ids[ids].iter().copied()
    }
    fn count(&self, row: usize) -> f64 {
        self.counts[row]
    }
}

/// The input's ECs of one component, in packing order.
pub(super) struct ClassRows<'a> {
    pub(super) input: &'a EcCountsInput,
    /// Leading transcripts of an EC, and the EC.
    pub(super) order: &'a [(u64, u32)],
    pub(super) offsets: Vec<usize>,
    /// Component-local number of every transcript.
    pub(super) local: &'a [u32],
    /// Give the number of each EC in place of its count.
    pub(super) ids: bool,
}

impl RowSource for ClassRows<'_> {
    fn len(&self) -> usize {
        self.order.len()
    }
    fn edges_before(&self, row: usize) -> usize {
        self.offsets[row]
    }
    fn members(&self, row: usize) -> impl Iterator<Item = u32> {
        let ec = &self.input.ec_list.classes[self.order[row].1 as usize];
        ec.iter().map(|&t| self.local[t as usize])
    }
    fn count(&self, row: usize) -> f64 {
        let id = self.order[row].1;
        f64::from(if self.ids {
            id
        } else {
            self.input.counts[id as usize]
        })
    }
}

thread_local! {
    /// Sum of each pattern of the unit being run.
    static SUMS: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
}

impl Unit {
    /// Collect every row's `count / denominator` in the patterns' scales.
    pub(super) fn accumulate(&mut self, x: &[Group]) {
        let rows = kernel::Rows {
            runs: &self.runs,
            refs: &self.refs,
            counts: &self.counts,
        };
        SUMS.with_borrow_mut(|sums| {
            // SAFETY: `pack` keeps references below `patterns.len()`.
            unsafe { kernel::best().collect(&self.patterns, x, rows, sums, &mut self.scales) }
        });
    }

    /// Number the patterns in ascending order, so that a region's patterns
    /// are consecutive, and store the rows by length.
    fn finish(&mut self, offsets: &[u32], counts: &[f64]) {
        let mut order: Vec<u32> = (0..self.patterns.len() as u32).collect();
        order.sort_by_key(|&i| (self.patterns[i as usize] >> 8) / REGION as u32);
        let mut rank = vec![0u16; order.len()];
        for (new, &old) in order.iter().enumerate() {
            rank[old as usize] = new as u16;
        }
        for r in &mut self.refs {
            *r = rank[*r as usize];
        }
        self.patterns = order.iter().map(|&i| self.patterns[i as usize]).collect();
        self.scales = vec![0.0; order.len()];
        self.order = (0..counts.len() as u32).collect();
        let length = |row: u32| offsets[row as usize + 1] - offsets[row as usize];
        self.order.sort_by_key(|&row| length(row));
        let mut refs = Vec::with_capacity(self.refs.len());
        for &row in &self.order {
            match self.runs.last_mut() {
                Some((l, rows)) if *l == length(row) => *rows += 1,
                _ => self.runs.push((length(row), 1)),
            }
            let bounds = offsets[row as usize] as usize..offsets[row as usize + 1] as usize;
            refs.extend_from_slice(&self.refs[bounds]);
        }
        self.refs = refs;
        // Counts of reads are whole and below 2^32.
        self.counts = self
            .order
            .iter()
            .map(|&row| counts[row as usize] as u32)
            .collect();
    }
}

/// Finds repeated patterns while a unit is packed. Entries of earlier units
/// are told apart by their stamp, so nothing is cleared between units.
pub(super) struct Packer {
    table: Vec<(u32, u32, u16)>,
    stamp: u32,
}

impl Packer {
    const SLOTS: usize = 1 << 17;

    pub(super) fn new() -> Self {
        Self {
            table: vec![(0, 0, 0); Self::SLOTS],
            stamp: 0,
        }
    }

    fn pattern(&mut self, patterns: &mut Vec<u32>, pattern: u32) -> u16 {
        let mut at = (pattern.wrapping_mul(0x9e37_79b1) >> 15) as usize;
        loop {
            let entry = &mut self.table[at];
            if entry.1 != self.stamp {
                let id = patterns.len() as u16;
                *entry = (pattern, self.stamp, id);
                patterns.push(pattern);
                return id;
            }
            if entry.0 == pattern {
                return entry.2;
            }
            at = (at + 1) % Self::SLOTS;
        }
    }

    /// Pack a range of rows; more than one unit only if 16-bit references
    /// could run out.
    pub(super) fn pack(
        &mut self,
        rows: &impl RowSource,
        range: std::ops::Range<usize>,
        units: &mut Vec<Unit>,
    ) {
        let mut row = range.start;
        while row < range.end {
            self.stamp += 1;
            let mut unit = Unit::default();
            let mut counts = Vec::new();
            let mut offsets = vec![0u32];
            while row < range.end {
                let members = rows.edges_before(row + 1) - rows.edges_before(row);
                // One row adds at most one pattern per member.
                if unit.patterns.len() + members > 1 << 16 && !counts.is_empty() {
                    break;
                }
                let mut current = 0u32;
                for id in rows.members(row) {
                    let group = id / SPAN as u32;
                    if current != 0 && current >> 8 != group {
                        unit.refs.push(self.pattern(&mut unit.patterns, current));
                        current = 0;
                    }
                    current |= group << 8 | 1 << (id % SPAN as u32);
                }
                unit.refs.push(self.pattern(&mut unit.patterns, current));
                offsets.push(unit.refs.len() as u32);
                counts.push(rows.count(row));
                row += 1;
            }
            unit.finish(&offsets, &counts);
            units.push(unit);
        }
    }
}
