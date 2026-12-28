//! Connected components: how they are found, updated and taken apart.

use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use rayon::prelude::*;

use super::super::EcCountsInput;
use super::pack::{ClassRows, Packer, RowSource, Rows, Unit};
use super::{BLOCKS, Group, LANES, REGION, SPAN, SPLIT_EDGES, ZERO, kernel, team};

/// One connected component with component-local transcript IDs.
pub(super) struct Component {
    /// Position of each local transcript in the caller's arrays.
    pub(super) targets: Vec<u32>,
    pub(super) alpha: Vec<f64>,
    pub(super) single: Vec<f64>,
    pub(super) inverse: Vec<f64>,
    pub(super) units: Vec<Unit>,
    /// Members of all rows, before any sharing.
    pub(super) edges: usize,
    /// Units and regions run on the whole pool.
    pub(super) parallel: bool,
    /// For each region, the units with patterns in it and the first of those.
    pub(super) region_units: Vec<Vec<(u32, u32)>>,
    /// Bit i: some transcript still changed in round i of the current tile.
    pub(super) changed: u64,
    pub(super) fixed: bool,
    pub(super) updates: usize,
    pub(super) edge_updates: u64,
}

#[derive(Default)]
pub(super) struct Scratch {
    pub(super) x: Vec<Group>,
    pub(super) acc: Vec<Group>,
}

/// Disjoint sets of transcripts. The smallest member stands for its set, which
/// keeps components and their transcripts in order.
struct Sets(Vec<u32>);

impl Sets {
    fn new(transcripts: usize) -> Self {
        Self((0..transcripts as u32).collect())
    }

    fn root(&mut self, mut i: u32) -> u32 {
        while self.0[i as usize] != i {
            self.0[i as usize] = self.0[self.0[i as usize] as usize];
            i = self.0[i as usize];
        }
        i
    }

    /// Join the set with this root and that of `member`; returns the root.
    fn join(&mut self, root: u32, member: u32) -> u32 {
        if self.0[member as usize] == root {
            return root;
        }
        let other = self.root(member);
        self.0[root.max(other) as usize] = root.min(other);
        root.min(other)
    }
}

impl Component {
    /// A component without rows.
    fn new(targets: Vec<u32>, alpha: Vec<f64>, single: Vec<f64>, inverse: Vec<f64>) -> Self {
        Self {
            targets,
            alpha,
            single,
            inverse,
            units: Vec::new(),
            edges: 0,
            parallel: false,
            region_units: Vec::new(),
            changed: 0,
            fixed: false,
            updates: 0,
            edge_updates: 0,
        }
    }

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
        let regions = self.alpha.len().div_ceil(SPAN * REGION);
        self.region_units = region_units(self.units.iter(), regions);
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
    pub(super) fn run_tile(&mut self, rounds: usize, scratch: &mut Scratch) {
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
    pub(super) fn prune(&mut self, limit: f64) -> Option<Rows> {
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
    pub(super) fn disconnect(self, rows: &Rows, split: bool) -> Vec<Component> {
        let n = self.alpha.len();
        let mut sets = Sets::new(n);
        for bounds in rows.offsets.windows(2) {
            let row = &rows.ids[bounds[0] as usize..bounds[1] as usize];
            let first = sets.root(row[0]);
            row[1..].iter().fold(first, |set, &id| sets.join(set, id));
        }
        let mut part = vec![u32::MAX; n];
        let mut local = vec![0u32; n];
        let mut parts: Vec<Component> = Vec::new();
        let mut part_rows: Vec<Rows> = Vec::new();
        for i in 0..n {
            let r = sets.root(i as u32) as usize;
            if r == i {
                part[i] = parts.len() as u32;
                let mut c = Component::new(Vec::new(), Vec::new(), Vec::new(), Vec::new());
                c.updates = self.updates;
                parts.push(c);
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

/// For each region, the units with patterns in it and the first of those.
pub(super) fn region_units<'a>(
    units: impl Iterator<Item = &'a Unit>,
    regions: usize,
) -> Vec<Vec<(u32, u32)>> {
    let mut region_units = vec![Vec::new(); regions];
    for (u, unit) in units.enumerate() {
        let mut at = 0;
        while let Some(&p) = unit.patterns.get(at) {
            let region = (p >> 8) as usize / REGION;
            region_units[region].push((u as u32, at as u32));
            let end = (((region + 1) * REGION) as u32) << 8;
            at += unit.patterns[at..].partition_point(|&p| p < end);
        }
    }
    region_units
}

/// Find the connected components. Returns them with the counts of the
/// single-transcript ECs, which are final for transcripts in no component.
/// With `ids`, rows have the number of their EC in place of its count.
pub(super) fn build(
    input: &EcCountsInput,
    eff_lens: &[f64],
    start: f64,
    split: bool,
    ids: bool,
) -> (Vec<Component>, Vec<f64>) {
    let mut fixed = vec![0.0; eff_lens.len()];
    let mut sets = Sets::new(eff_lens.len());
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
                owner[first as usize] = 0;
                let mut set = sets.root(first);
                for &t in &ec[1..] {
                    owner[t as usize] = 0;
                    set = sets.join(set, t);
                }
            }
        }
    }
    let mut targets: Vec<Vec<u32>> = Vec::new();
    for t in 0..eff_lens.len() {
        if owner[t] == NONE {
            continue;
        }
        let first = sets.root(t as u32) as usize;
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
    drop(sets);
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
        let single = targets.iter().map(|&t| fixed[t as usize]).collect();
        let inverse = targets
            .iter()
            .map(|&t| 1.0 / eff_lens[t as usize])
            .collect();
        let alpha = vec![start; targets.len()];
        let mut component = Component::new(targets, alpha, single, inverse);
        let rows = ClassRows {
            input,
            order: rows,
            offsets,
            local: &local,
            ids,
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
