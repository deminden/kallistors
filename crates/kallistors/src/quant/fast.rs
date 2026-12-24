//! Opt-in fast EM. Not bit-compatible with the default engine.
//!
//! The default engine stores `count / length` on every edge and adds products
//! in kallisto's order. The count cancels between an EC's denominator and its
//! contributions, so the same update only needs `alpha / length` once per
//! transcript: an edge becomes a bare 32-bit ID, a denominator is a gathered
//! sum and a contribution is one scalar added to every member. The equations
//! are unchanged; the rounding is not.
//!
//! ECs of one gene share long stretches of transcripts. Within a unit of rows
//! every distinct stretch (a pattern: up to eight adjacent transcripts) is
//! summed once per round and rows refer to it, so a round touches far fewer
//! values than the ECs have members.
//!
//! The engine runs exactly the rounds that kallisto's global stopping rule
//! selects. Rounding differences reached 1.5e-8 counts in validation.

use super::*;

mod kernel;
mod team;

use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

/// Rounds between global checks of the stopping rule.
const TILE: usize = 64;
/// Components with more edges than this run their rows on the whole pool.
const SPLIT_EDGES: usize = 131_072;
/// Row units of a split component. Fixed, so sums do not depend on threads.
const BLOCKS: usize = 64;
/// Pattern groups per region of a split component, updated by one task.
const REGION: usize = 256;
/// A component rests once no transcript moves by more than this (relative) in
/// one round. Relative only, so a tiny but growing transcript never rests.
const REST: f64 = 1e-13;

/// Counts below this are about to underflow and leave the later rounds. A
/// larger cutoff is unsafe: a transcript can fall below 1e-40 and recover.
const NEGLIGIBLE: f64 = 1e-300;

/// One connected component with component-local transcript IDs.
struct Component {
    /// Position of each local transcript in the caller's arrays.
    targets: Vec<u32>,
    alpha: Vec<f64>,
    single: Vec<f64>,
    inverse: Vec<f64>,
    units: Vec<Unit>,
    /// Members of all rows, before any sharing.
    edges: usize,
    /// Units and regions run on the whole pool.
    parallel: bool,
    /// For each region, the units with patterns in it and the first of those.
    region_units: Vec<Vec<(u32, u32)>>,
    /// Bit i: some transcript still changed in round i of the current tile.
    changed: u64,
    fixed: bool,
    updates: usize,
    edge_updates: u64,
}

type Lanes = [f64; LANES];
/// The adjacent transcripts one pattern can address.
type Group = [Lanes; 2];
const SPAN: usize = 2 * LANES;
const ZERO: Group = [[0.0; LANES]; 2];

/// Consecutive rows of a component and the patterns they share.
#[derive(Default)]
struct Unit {
    /// `group << 8 | members` for each distinct pattern, ascending.
    patterns: Vec<u32>,
    /// Scale collected by each pattern in the current round.
    scales: Vec<f64>,
    /// Rows are stored by length, so that the row loops never mispredict their
    /// end: `(patterns per row, rows)` for each run of equal lengths.
    runs: Vec<(u32, u32)>,
    /// Index into `patterns` for every member of every row.
    refs: Vec<u16>,
    counts: Vec<u32>,
    /// Where each stored row stands in the unit's sorted rows.
    order: Vec<u32>,
}

/// Plain rows, only materialized while a component is (re)built.
struct Rows {
    offsets: Vec<u32>,
    ids: Vec<u32>,
    counts: Vec<f64>,
}

/// Rows to pack: transcripts ascending, component-local.
trait RowSource: Sync {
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
struct ClassRows<'a> {
    input: &'a EcCountsInput,
    /// Leading transcripts of an EC, and the EC.
    order: &'a [(u64, u32)],
    offsets: Vec<usize>,
    /// Component-local number of every transcript.
    local: &'a [u32],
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
        f64::from(self.input.counts[self.order[row].1 as usize])
    }
}

#[derive(Default)]
struct Scratch {
    x: Vec<Group>,
    acc: Vec<Group>,
}

thread_local! {
    /// Sum of each pattern of the unit being run.
    static SUMS: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Transcripts per vector group.
const LANES: usize = 4;

impl Unit {
    /// Collect every row's `count / denominator` in the patterns' scales.
    fn accumulate(&mut self, x: &[Group]) {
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
struct Packer {
    table: Vec<(u32, u32, u16)>,
    stamp: u32,
}

impl Packer {
    const SLOTS: usize = 1 << 17;

    fn new() -> Self {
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
    fn pack(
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

/// Deal components that are not at rest into bins of similar work, heaviest
/// first.
fn bins(components: &mut [Component], bins: usize) -> Vec<Vec<&mut Component>> {
    let mut out: Vec<Vec<&mut Component>> = (0..bins).map(|_| Vec::new()).collect();
    let mut heap: std::collections::BinaryHeap<_> =
        (0..bins).map(|b| std::cmp::Reverse((0usize, b))).collect();
    for c in components.iter_mut().filter(|c| !c.fixed) {
        let std::cmp::Reverse((load, b)) = heap.pop().expect("at least one bin");
        heap.push(std::cmp::Reverse((load + 64 + c.edges, b)));
        out[b].push(c);
    }
    out
}

impl Component {
    /// Build the units from plain rows.
    fn pack(&mut self, rows: &impl RowSource, split: bool) {
        let count = rows.len();
        self.edges = rows.edges_before(count);
        self.parallel = split && self.edges > SPLIT_EDGES;
        self.units.clear();
        self.region_units.clear();
        thread_local! {
            static PACKER: std::cell::RefCell<Packer> = std::cell::RefCell::new(Packer::new());
        }
        let pack = |range: std::ops::Range<usize>| {
            let mut units = Vec::new();
            PACKER.with_borrow_mut(|packer| packer.pack(rows, range, &mut units));
            units
        };
        if !self.parallel {
            self.units = pack(0..count);
            return;
        }
        let bound = |block: usize| {
            let goal = self.edges * block / BLOCKS;
            let (mut low, mut high) = (0, count);
            while low < high {
                let middle = (low + high) / 2;
                if rows.edges_before(middle) < goal {
                    low = middle + 1;
                } else {
                    high = middle;
                }
            }
            low
        };
        self.units = (0..BLOCKS)
            .into_par_iter()
            .with_max_len(1)
            .flat_map_iter(|block| pack(bound(block)..bound(block + 1)))
            .collect();
        self.region_units = vec![Vec::new(); self.alpha.len().div_ceil(SPAN * REGION)];
        for (u, unit) in self.units.iter().enumerate() {
            let mut last = usize::MAX;
            for (i, &p) in unit.patterns.iter().enumerate() {
                let region = (p >> 8) as usize / REGION;
                if region != last {
                    self.region_units[region].push((u as u32, i as u32));
                    last = region;
                }
            }
        }
    }

    /// The plain rows behind the units.
    fn unpack(&self) -> Rows {
        let mut rows = Rows {
            offsets: vec![0],
            ids: Vec::with_capacity(self.edges),
            counts: Vec::new(),
        };
        for unit in &self.units {
            let mut starts = vec![(0usize, 0usize, 0usize); unit.order.len()];
            let (mut start, mut stored) = (0, 0);
            for &(length, count) in &unit.runs {
                for _ in 0..count {
                    starts[unit.order[stored] as usize] = (start, length as usize, stored);
                    start += length as usize;
                    stored += 1;
                }
            }
            for (start, length, stored) in starts {
                for &r in &unit.refs[start..start + length] {
                    let pattern = unit.patterns[r as usize];
                    let base = (pattern >> 8) * SPAN as u32;
                    let mut members = pattern & 255;
                    while members != 0 {
                        rows.ids.push(base + members.trailing_zeros());
                        members &= members - 1;
                    }
                }
                rows.offsets.push(rows.ids.len() as u32);
                rows.counts.push(f64::from(unit.counts[stored]));
            }
        }
        rows
    }

    /// One plain EM update of `alpha` by this thread. On entry and exit `x` holds
    /// `alpha * inverse`. Returns whether a transcript changed by kallisto's
    /// measure, and whether all of them are at rest.
    fn update(&mut self, x: &mut [Group], acc: &mut Vec<Group>) -> (bool, bool) {
        self.updates += 1;
        self.edge_updates += self.edges as u64;
        let kernel = kernel::best();
        acc.clear();
        acc.resize(x.len(), ZERO);
        for unit in &mut self.units {
            unit.accumulate(x);
            kernel.scatter(&unit.patterns, &unit.scales, 0, acc);
        }
        let targets = kernel::Targets {
            alpha: &mut self.alpha,
            x,
            single: &self.single,
            inverse: &self.inverse,
        };
        kernel.apply(targets, acc)
    }

    /// `rounds` plain updates, recording which rounds still changed.
    fn run_tile(&mut self, rounds: usize, scratch: &mut Scratch) {
        self.changed = 0;
        if self.fixed {
            return;
        }
        let Scratch { x, acc } = scratch;
        // Every lane a row can select is overwritten; padding is never read.
        x.resize(self.alpha.len().div_ceil(SPAN), [[0.0; LANES]; 2]);
        let lanes = x.as_flattened_mut().as_flattened_mut();
        for ((x, &alpha), &inverse) in lanes.iter_mut().zip(&self.alpha).zip(&self.inverse) {
            *x = alpha * inverse;
        }
        if self.parallel {
            return self.run_on_pool(rounds, x);
        }
        for round in 0..rounds {
            let (changed, identical) = self.update(x, acc);
            if changed {
                self.changed |= 1 << round;
            }
            if identical {
                self.fixed = true;
                break;
            }
        }
    }

    /// As `run_tile`, by all threads of the pool together.
    fn run_on_pool(&mut self, rounds: usize, x: &mut [Group]) {
        let members = rayon::current_num_threads();
        let kernel = kernel::best();
        let barrier = team::Barrier::new(members);
        let unit_claims = team::Claims::new(self.units.len(), members);
        let region_claims = team::Claims::new(self.region_units.len(), members);
        let units = team::Shared::new(&mut self.units);
        let alpha = team::Shared::new(&mut self.alpha);
        let x = team::Shared::new(x);
        let (single, inverse) = (&self.single, &self.inverse);
        let region_units = &self.region_units;
        // Found by any member in the current round.
        let (changed, moved) = (AtomicBool::new(false), AtomicBool::new(false));
        let (changed_rounds, done) = (AtomicU64::new(0), AtomicUsize::new(0));
        let rest = AtomicBool::new(false);
        rayon::broadcast(|context| {
            let member = context.index();
            let team = barrier.join();
            for round in 0..rounds {
                // SAFETY: units are claimed once; `x` is only read in this phase.
                unit_claims.each(member, |unit| unsafe {
                    units.part(unit, 1)[0].accumulate(x.all());
                });
                team.wait(|| unit_claims.reset());
                region_claims.each(member, |region| {
                    // SAFETY: units are only read in this phase, and regions,
                    // which are parts of `alpha` and `x`, are claimed once.
                    let (units, alpha, x) = unsafe {
                        (
                            units.all(),
                            alpha.part(region, REGION * SPAN),
                            x.part(region, REGION),
                        )
                    };
                    let first = region * REGION;
                    let mut acc = [ZERO; REGION];
                    for &(unit, start) in &region_units[region] {
                        let unit = &units[unit as usize];
                        let patterns = &unit.patterns[start as usize..];
                        let end = ((first + REGION) as u32) << 8;
                        let len = patterns.partition_point(|&p| p < end);
                        let scales = &unit.scales[start as usize..];
                        kernel.scatter(&patterns[..len], scales, first, &mut acc);
                    }
                    let targets = kernel::Targets {
                        alpha,
                        x,
                        single: &single[first * SPAN..],
                        inverse: &inverse[first * SPAN..],
                    };
                    let (region_changed, at_rest) = kernel.apply(targets, &acc);
                    if region_changed {
                        changed.store(true, Ordering::Relaxed);
                    }
                    if !at_rest {
                        moved.store(true, Ordering::Relaxed);
                    }
                });
                team.wait(|| {
                    region_claims.reset();
                    if changed.swap(false, Ordering::Relaxed) {
                        changed_rounds.fetch_or(1 << round, Ordering::Relaxed);
                    }
                    if !moved.swap(false, Ordering::Relaxed) {
                        rest.store(true, Ordering::Relaxed);
                    }
                    done.store(round + 1, Ordering::Relaxed);
                });
                if rest.load(Ordering::Relaxed) {
                    break;
                }
            }
        });
        let done = done.into_inner();
        self.changed = changed_rounds.into_inner();
        self.fixed = rest.into_inner();
        self.updates += done;
        self.edge_updates += done as u64 * self.edges as u64;
    }

    /// Remove transcripts below `limit` and rows that no longer need sharing.
    /// Returns the remaining rows, still unpacked, if anything was removed.
    fn prune(&mut self, limit: f64) -> Option<Rows> {
        let keep = |a: f64, s: f64| a >= limit || s > 0.0;
        let kept = self
            .alpha
            .iter()
            .zip(&self.single)
            .filter(|&(&a, &s)| keep(a, s))
            .count();
        // Rewriting the rows takes as long as several updates and, in a large
        // component, keeps the other threads waiting. Zeros have the same
        // effect on the rest, so that this only pays when much is gone.
        if kept * 4 > self.alpha.len() * 3 {
            for (alpha, &single) in self.alpha.iter_mut().zip(&self.single) {
                if !keep(*alpha, single) {
                    *alpha = 0.0;
                }
            }
            return None;
        }
        let Rows {
            mut offsets,
            mut ids,
            mut counts,
        } = self.unpack();
        let mut map = vec![u32::MAX; self.alpha.len()];
        let mut n = 0usize;
        for (i, slot) in map.iter_mut().enumerate() {
            if keep(self.alpha[i], self.single[i]) {
                *slot = n as u32;
                self.alpha[n] = self.alpha[i];
                self.single[n] = self.single[i];
                self.inverse[n] = self.inverse[i];
                self.targets[n] = self.targets[i];
                n += 1;
            }
        }
        let mut write = 0usize;
        let mut rows = 0usize;
        for row in 0..counts.len() {
            let range = offsets[row] as usize..offsets[row + 1] as usize;
            let start = write;
            for edge in range {
                let id = map[ids[edge] as usize];
                if id != u32::MAX {
                    ids[write] = id;
                    write += 1;
                }
            }
            match write - start {
                // Unreachable while a row's mass exceeds the limit; keep safe.
                0 => {}
                1 => {
                    self.single[ids[start] as usize] += counts[row];
                    write = start;
                }
                _ => {
                    offsets[rows] = start as u32;
                    counts[rows] = counts[row];
                    rows += 1;
                }
            }
        }
        offsets[rows] = write as u32;
        offsets.truncate(rows + 1);
        counts.truncate(rows);
        ids.truncate(write);
        self.alpha.truncate(n);
        self.single.truncate(n);
        self.inverse.truncate(n);
        self.targets.truncate(n);
        Some(Rows {
            offsets,
            ids,
            counts,
        })
    }

    /// Separate parts that pruning disconnected. Every part keeps its rows and
    /// transcripts in order, so its updates are the ones it had before.
    fn disconnect(self, rows: &Rows, split: bool) -> Vec<Component> {
        let n = self.alpha.len();
        let mut parent: Vec<u32> = (0..n as u32).collect();
        fn root(parent: &mut [u32], mut i: u32) -> u32 {
            while parent[i as usize] != i {
                parent[i as usize] = parent[parent[i as usize] as usize];
                i = parent[i as usize];
            }
            i
        }
        for bounds in rows.offsets.windows(2) {
            let row = &rows.ids[bounds[0] as usize..bounds[1] as usize];
            let mut first = root(&mut parent, row[0]);
            for &id in &row[1..] {
                let other = root(&mut parent, id);
                // The smaller index stays root, which keeps parts ordered.
                let (low, high) = (first.min(other), first.max(other));
                parent[high as usize] = low;
                first = low;
            }
        }
        let mut part = vec![u32::MAX; n];
        let mut local = vec![0u32; n];
        let mut parts: Vec<Component> = Vec::new();
        let mut part_rows: Vec<Rows> = Vec::new();
        for i in 0..n {
            let r = root(&mut parent, i as u32) as usize;
            if r == i {
                part[i] = parts.len() as u32;
                parts.push(Component {
                    targets: Vec::new(),
                    alpha: Vec::new(),
                    single: Vec::new(),
                    inverse: Vec::new(),
                    units: Vec::new(),
                    edges: 0,
                    parallel: false,
                    region_units: Vec::new(),
                    changed: 0,
                    fixed: false,
                    updates: self.updates,
                    edge_updates: 0,
                });
                part_rows.push(Rows {
                    offsets: vec![0],
                    ids: Vec::new(),
                    counts: Vec::new(),
                });
            }
            part[i] = part[r];
            let c = &mut parts[part[i] as usize];
            local[i] = c.alpha.len() as u32;
            c.targets.push(self.targets[i]);
            c.alpha.push(self.alpha[i]);
            c.single.push(self.single[i]);
            c.inverse.push(self.inverse[i]);
        }
        if let Some(first) = parts.first_mut() {
            first.edge_updates = self.edge_updates;
        }
        for (bounds, &count) in rows.offsets.windows(2).zip(&rows.counts) {
            let row = &rows.ids[bounds[0] as usize..bounds[1] as usize];
            let owner = part[row[0] as usize] as usize;
            let rows = &mut part_rows[owner];
            rows.ids.extend(row.iter().map(|&id| local[id as usize]));
            rows.offsets.push(rows.ids.len() as u32);
            rows.counts.push(count);
        }
        for (c, rows) in parts.iter_mut().zip(&part_rows) {
            c.pack(rows, split);
        }
        parts
    }
}

/// Find the connected components. Returns them with the counts of the
/// single-transcript ECs, which are final for transcripts in no component.
fn build(
    input: &EcCountsInput,
    eff_lens: &[f64],
    start: f64,
    split: bool,
) -> (Vec<Component>, Vec<f64>) {
    let mut fixed = vec![0.0; eff_lens.len()];
    // Union-find in which the smallest transcript is the root.
    let mut parent: Vec<u32> = (0..eff_lens.len() as u32).collect();
    fn root(parent: &mut [u32], mut i: u32) -> u32 {
        while parent[i as usize] != i {
            parent[i as usize] = parent[parent[i as usize] as usize];
            i = parent[i as usize];
        }
        i
    }
    const NONE: u32 = u32::MAX;
    // Component of a transcript, and its number there.
    let mut owner = vec![NONE; eff_lens.len()];
    let mut local = vec![0u32; eff_lens.len()];
    let mut multi = Vec::new();
    for (id, (ec, &count)) in input.ec_list.classes.iter().zip(&input.counts).enumerate() {
        match ec.as_slice() {
            [] => {}
            &[t] => {
                if let Some(slot) = fixed.get_mut(t as usize) {
                    *slot = f64::from(count);
                }
            }
            _ if count == 0 => {}
            &[first, second, ..] => {
                multi.push((u64::from(first) << 32 | u64::from(second), id as u32));
                let mut low = root(&mut parent, first);
                owner[first as usize] = 0;
                for &t in &ec[1..] {
                    owner[t as usize] = 0;
                    if parent[t as usize] == low {
                        continue;
                    }
                    let other = root(&mut parent, t);
                    let high = low.max(other);
                    low = low.min(other);
                    parent[high as usize] = low;
                }
            }
        }
    }
    let mut targets: Vec<Vec<u32>> = Vec::new();
    for t in 0..eff_lens.len() {
        if owner[t] == NONE {
            continue;
        }
        let first = root(&mut parent, t as u32) as usize;
        if first == t {
            owner[t] = targets.len() as u32;
            targets.push(Vec::new());
        } else {
            owner[t] = owner[first];
        }
        let targets = &mut targets[owner[t] as usize];
        local[t] = targets.len() as u32;
        targets.push(t as u32);
    }
    drop(parent);
    // Neighbouring rows share members, so that few patterns are new in each
    // and a unit stays within few regions.
    let sort_key = |&(key, _): &(u64, u32)| (owner[(key >> 32) as usize], key);
    let list = |&(_, id): &(u64, u32)| &input.ec_list.classes[id as usize][2..];
    let compare = |a: &(u64, u32), b: &(u64, u32)| {
        sort_key(a)
            .cmp(&sort_key(b))
            .then_with(|| list(a).cmp(list(b)))
    };
    if split {
        multi.par_sort_unstable_by(compare);
    } else {
        multi.sort_unstable_by(compare);
    }
    let make = |(rows, targets): (&[(u64, u32)], Vec<u32>)| {
        let mut offsets = vec![0];
        let mut edges = 0;
        for &(_, id) in rows {
            edges += input.ec_list.classes[id as usize].len();
            offsets.push(edges);
        }
        let mut component = Component {
            alpha: vec![start; targets.len()],
            single: targets.iter().map(|&t| fixed[t as usize]).collect(),
            inverse: targets
                .iter()
                .map(|&t| 1.0 / eff_lens[t as usize])
                .collect(),
            targets,
            units: Vec::new(),
            edges: 0,
            parallel: false,
            region_units: Vec::new(),
            changed: 0,
            fixed: false,
            updates: 0,
            edge_updates: 0,
        };
        let rows = ClassRows {
            input,
            order: rows,
            offsets,
            local: &local,
        };
        component.pack(&rows, split);
        component
    };
    let rows = multi.chunk_by(|a, b| sort_key(a).0 == sort_key(b).0);
    let parts: Vec<_> = rows.zip(targets).collect();
    let components = if split {
        parts.into_par_iter().map(make).collect()
    } else {
        parts.into_iter().map(make).collect()
    };
    (components, fixed)
}

/// Quantify with the fast engine. Sequence bias is not supported.
pub fn em_quantify_fast(
    input: EcCountsInput,
    transcript_lengths: &[u32],
    fragment_length_hist: Option<&[u32]>,
    options: QuantOptions,
    threads: usize,
) -> Result<QuantResult> {
    if options.bias {
        return Err(Error::InvalidFormat(
            "fast EM does not support sequence bias".into(),
        ));
    }
    let num_trans = transcript_lengths.len();
    if num_trans == 0 {
        return Err(Error::InvalidFormat("no transcripts provided".into()));
    }
    if input.ec_list.classes.len() != input.counts.len() {
        return Err(Error::InvalidFormat(
            "EC list and counts length mismatch".into(),
        ));
    }
    // A single row must fit one unit's 16-bit references.
    if input.ec_list.classes.iter().any(|ec| ec.len() > 1 << 16) {
        return em_quantify_owned_with_fragment_histogram_threaded(
            input,
            transcript_lengths,
            None,
            None,
            fragment_length_hist,
            options,
            threads,
        );
    }
    let clock = std::time::Instant::now();
    let means = if let Some(histogram) = fragment_length_hist {
        empirical_frag_lens_by_transcript(transcript_lengths, histogram)?
    } else {
        mean_frag_lens_by_transcript(
            transcript_lengths,
            options.mean_fragment_length,
            options.fragment_length_sd,
        )
    };
    let eff_lengths = calc_eff_lens(transcript_lengths, &means);
    if input.counts.len() >= u32::MAX as usize || num_trans >= 1 << 27 {
        return Err(Error::InvalidFormat("input too large for fast EM".into()));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .map_err(|err| Error::InvalidFormat(format!("failed to build EM thread pool: {err}")))?;
    let laid_out = clock.elapsed();
    let (mut components, mut est_counts) =
        pool.install(|| build(&input, &eff_lengths, 1.0 / num_trans as f64, threads > 1));
    drop(input);
    // Large components first, so the parallel loop ends evenly.
    components.sort_by_key(|c| std::cmp::Reverse(c.edges));
    let total_edges: usize = components.iter().map(|c| c.edges).sum();
    let largest = components.first().map_or(0, |c| c.edges);
    let prepared = clock.elapsed();
    let split = components.iter().take_while(|c| c.parallel).count();
    let rounds = pool.install(|| run_kallisto(&mut components, split, options));
    let iterated = clock.elapsed();
    // kallisto's ending: zero tiny abundances, then one more plain update.
    pool.install(|| {
        components
            .par_iter_mut()
            .for_each_init(Scratch::default, |s, c| {
                for a in &mut c.alpha {
                    if *a < ALPHA_LIMIT / 10.0 {
                        *a = 0.0;
                    }
                }
                c.fixed = false;
                c.run_tile(1, s);
            });
    });
    for c in &components {
        for (&t, &a) in c.targets.iter().zip(&c.alpha) {
            est_counts[t as usize] = a;
        }
    }
    if crate::timing::is_enabled() {
        let updates = components.iter().map(|c| c.updates).max().unwrap_or(0);
        let edge_updates: u64 = components.iter().map(|c| c.edge_updates).sum();
        eprintln!(
            "[fast-em] components={} split={split} edges={total_edges} largest={largest} rounds={rounds} max_updates={updates} edge_updates={edge_updates} layout={:.4}s build={:.4}s iterate={:.4}s total={:.4}s",
            components.len(),
            laid_out.as_secs_f64(),
            (prepared - laid_out).as_secs_f64(),
            (iterated - prepared).as_secs_f64(),
            clock.elapsed().as_secs_f64(),
        );
    }
    let tpm = counts_to_tpm(&est_counts, &eff_lengths);
    Ok(QuantResult {
        est_counts,
        tpm,
        eff_lengths,
        post_bias: None,
    })
}

/// Run the rounds kallisto runs: stop at the first round past the minimum in
/// which no component changes. A tile that overshoots is repeated from its
/// saved start for exactly the needed rounds.
fn run_kallisto(components: &mut Vec<Component>, mut split: usize, options: QuantOptions) -> usize {
    let mut done = 0;
    let mut scratch = Scratch::default();
    while done < options.max_iter {
        let rounds = TILE.min(options.max_iter - done);
        // A tile inside the mandatory rounds can never be the last one.
        let can_stop = done + rounds > options.min_rounds + 1;
        let saved: Vec<(Vec<f64>, bool)> = if can_stop {
            components
                .par_iter()
                .map(|c| (c.alpha.clone(), c.fixed))
                .collect()
        } else {
            Vec::new()
        };
        let mut tile = |components: &mut [Component], split: usize, rounds: usize| {
            let (large, small) = components.split_at_mut(split);
            small.iter_mut().for_each(|c| c.changed = 0);
            for c in large {
                c.run_tile(rounds, &mut scratch);
            }
            bins(small, 4 * rayon::current_num_threads())
                .into_par_iter()
                .with_max_len(1)
                .for_each_init(Scratch::default, |s, bin| {
                    for c in bin {
                        c.run_tile(rounds, s);
                    }
                });
        };
        tile(components, split, rounds);
        let changed = components.iter().fold(0u64, |bits, c| bits | c.changed);
        let stop = (0..rounds)
            .find(|&round| done + round > options.min_rounds && changed >> round & 1 == 0);
        if let Some(round) = stop {
            if round + 1 < rounds {
                for (c, (alpha, fixed)) in components.iter_mut().zip(saved) {
                    c.alpha = alpha;
                    c.fixed = fixed;
                }
                tile(components, split, round + 1);
            }
            return done + round + 1;
        }
        done += rounds;
        let threads = rayon::current_num_threads();
        *components = std::mem::take(components)
            .into_par_iter()
            .flat_map_iter(|mut c| match c.prune(NEGLIGIBLE) {
                Some(rows) => c.disconnect(&rows, threads > 1),
                None => vec![c],
            })
            .collect();
        components.sort_by_key(|c| std::cmp::Reverse(c.edges));
        split = components.iter().take_while(|c| c.parallel).count();
    }
    done
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Overlapping gene-like classes, one component large enough to split.
    fn input(genes: u32, per_gene: u32, rows: usize) -> (EcCountsInput, Vec<u32>) {
        let mut state = 7u64;
        let mut next = |n: u32| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 33) % u64::from(n)) as u32
        };
        let targets = genes * per_gene;
        let mut classes = std::collections::BTreeSet::new();
        while classes.len() < rows {
            let gene = next(genes) * per_gene;
            let mut ec: Vec<u32> = (0..1 + next(per_gene))
                .map(|_| gene + next(per_gene))
                .collect();
            if next(20) == 0 {
                ec.push(next(targets));
            }
            ec.sort_unstable();
            ec.dedup();
            classes.insert(ec);
        }
        let classes: Vec<_> = classes.into_iter().collect();
        let counts = classes.iter().map(|_| next(200)).collect();
        let lengths = (0..targets).map(|_| 300 + next(4000)).collect();
        (
            EcCountsInput {
                ec_list: EcList { classes },
                counts,
            },
            lengths,
        )
    }

    #[test]
    fn same_rounds_and_counts_as_the_default_engine() {
        for (genes, per_gene, rows) in [(40, 7, 400), (900, 60, 14_000)] {
            let options = QuantOptions::default();
            let (counts, lengths) = input(genes, per_gene, rows);
            let exact = em_quantify(&counts, &lengths, None, None, options).unwrap();
            for threads in [1, 4] {
                {
                    let (counts, _) = input(genes, per_gene, rows);
                    let got = em_quantify_fast(counts, &lengths, None, options, threads).unwrap();
                    assert_eq!(got.eff_lengths, exact.eff_lengths);
                    for (a, b) in got.est_counts.iter().zip(&exact.est_counts) {
                        assert!((a - b).abs() <= 1e-6, "{a} {b}");
                    }
                }
            }
        }
    }

    #[test]
    fn unusual_inputs_are_handled() {
        let run = |classes: Vec<Vec<u32>>, counts: Vec<u32>| {
            em_quantify_fast(
                EcCountsInput {
                    ec_list: EcList { classes },
                    counts,
                },
                &[500, 600, 700],
                None,
                QuantOptions::default(),
                2,
            )
        };
        assert_eq!(run(vec![], vec![]).unwrap().est_counts, [0.0; 3]);
        assert_eq!(
            run(vec![vec![1]], vec![9]).unwrap().est_counts,
            [0.0, 9.0, 0.0]
        );
        assert_eq!(run(vec![vec![0, 1]], vec![0]).unwrap().est_counts, [0.0; 3]);
        let shared: f64 = run(vec![vec![0, 1], vec![2]], vec![10, 5])
            .unwrap()
            .est_counts
            .iter()
            .sum();
        assert!((shared - 15.0).abs() < 1e-9);
        assert!(run(vec![vec![0]], vec![]).is_err());
    }
}
