//! Bootstrap samples of the default EM.
//!
//! All samples share one read-only layout of the components. Several samples
//! of a component run side by side in the lanes of a vector: they read the
//! same references once, and their arithmetic is that of one sample alone. A
//! component stops for each sample when it has converged there, and the lane
//! goes on with the next sample.

use std::sync::atomic::{AtomicBool, Ordering};

use super::resample::Resampler;
use super::settled::{self, Moving};
use super::*;
use crate::quant::bootstrap::SplitMix64;

/// Where the EM of a bootstrap sample starts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BootstrapStart {
    /// An independent random point for each sample. Transcripts that the reads
    /// cannot tell apart then differ between samples as much as the data allow.
    #[default]
    Random,
    /// The same abundance for all transcripts.
    Uniform,
}

/// Bootstrap samples to draw.
#[derive(Debug, Clone, Copy, Default)]
pub struct BootstrapOptions {
    pub samples: usize,
    pub seed: u64,
    pub start: BootstrapStart,
}

/// What the samples of a run have in common.
struct Plan {
    /// Reads of each class for every sample, in the order of `Layout`.
    counts: Vec<Vec<u32>>,
    /// Seeds of the starting points.
    starts: Vec<u64>,
    start: BootstrapStart,
    min_rounds: usize,
    max_iter: usize,
}

impl Plan {
    fn new(layouts: &Layouts, bootstrap: BootstrapOptions, options: QuantOptions) -> Self {
        let sampling = Resampler::new(&layouts.reads);
        let mut seeds = SplitMix64::new(bootstrap.seed);
        let (seeds, starts): (Vec<_>, Vec<_>) = (0..bootstrap.samples)
            .map(|_| (seeds.next_u64(), seeds.next_u64()))
            .unzip();
        let counts = seeds
            .into_par_iter()
            .with_max_len(1)
            .map(|seed| {
                let mut counts = sampling.sample(seed);
                // Read by transcripts without a class of their own.
                counts.push(0);
                counts
            })
            .collect();
        Self {
            counts,
            starts,
            start: bootstrap.start,
            min_rounds: options.min_rounds,
            max_iter: options.max_iter,
        }
    }

    /// Starting abundance of a transcript. Only ratios within a component
    /// matter. Exponential variables make every split of the reads between
    /// transcripts equally likely.
    fn start(&self, sample: usize, transcript: u32) -> f64 {
        match self.start {
            BootstrapStart::Uniform => 1.0,
            BootstrapStart::Random => {
                let mut rng = SplitMix64::new(self.starts[sample]);
                rng.advance(u64::from(transcript));
                let unit = ((rng.next_u64() >> 11) + 1) as f64 / (1u64 << 53) as f64;
                -unit.ln() + f64::EPSILON
            }
        }
    }
}

/// A component and where its classes stand in a sample's counts.
struct Layout {
    component: Component,
    /// Position of each transcript's own class; the last position is empty.
    single: Vec<u32>,
    /// Position of each unit's first row.
    rows: Vec<usize>,
}

impl Layout {
    /// Whether it is worth finding settled rows.
    fn settles(&self) -> bool {
        self.component.edges >= settled::EDGES
    }

    /// Reads of a sample in this component.
    fn total(&self, reads: &[u32]) -> f64 {
        let own = self.single.iter().map(|&at| u64::from(reads[at as usize]));
        let shared = self.rows.iter().zip(&self.component.units);
        let shared = shared.flat_map(|(&first, unit)| &reads[first..][..unit.counts.len()]);
        (own.sum::<u64>() + shared.map(|&n| u64::from(n)).sum::<u64>()) as f64
    }
}

/// Number a unit's patterns by region, then by how many members they have. A
/// region's patterns stay together, and the loops over members of patterns
/// become predictable.
fn sort_by_size(unit: &mut Unit) {
    let key = |p: u32| ((p >> 8) / REGION as u32, (p & 255).count_ones(), p);
    let mut order: Vec<u32> = (0..unit.patterns.len() as u32).collect();
    order.sort_unstable_by_key(|&i| key(unit.patterns[i as usize]));
    let mut rank = vec![0u16; order.len()];
    for (new, &old) in order.iter().enumerate() {
        rank[old as usize] = new as u16;
    }
    unit.refs.iter_mut().for_each(|r| *r = rank[*r as usize]);
    unit.patterns.sort_unstable_by_key(|&p| key(p));
}

/// Bootstrap samples differ by far more than single precision loses.
pub(super) type Real = f32;
pub(super) type Lanes<const K: usize> = [Real; K];

/// Abundances over length below this become zero before they are subnormal.
const VANISHED: Real = 1e-30;

/// `K` samples of one component.
struct State<const K: usize> {
    /// Abundance over length.
    x: Vec<Lanes<K>>,
    single: Vec<Lanes<K>>,
    counts: Vec<Vec<[u32; K]>>,
    scales: Vec<Vec<Lanes<K>>>,
    lanes: [Option<Lane>; K],
    /// Rounds since the first sample started, in a large component.
    age: usize,
    round: Round,
    /// When to compare rounds again.
    compare_at: usize,
    /// Whether the rows are sorted into moving and settled ones.
    sorted: bool,
    /// Whether a sample needs a complete update next, its last.
    complete: bool,
    moving: Vec<Moving<K>>,
    moving_regions: Vec<Vec<(u32, u32)>>,
    /// What the settled rows add to each transcript.
    settled: Vec<Lanes<K>>,
    /// Transcripts of each region that are not settled.
    ranges: Vec<Vec<(u16, u16)>>,
    /// `x` before the last round, if it is compared.
    before: Vec<Lanes<K>>,
}

/// What a round of a large component computes.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Round {
    /// All rows.
    Complete,
    /// All rows, and afterwards which of them are settled.
    Compared,
    /// The moving rows.
    Partial,
}

#[derive(Clone, Copy)]
struct Lane {
    sample: usize,
    rounds: usize,
    /// The next update is the last.
    last: bool,
}

impl<const K: usize> State<K> {
    fn new(layout: &Layout) -> Self {
        let c = &layout.component;
        Self {
            x: vec![[0.0; K]; c.targets.len()],
            single: vec![[0.0; K]; c.targets.len()],
            counts: c
                .units
                .iter()
                .map(|u| vec![[0; K]; u.counts.len()])
                .collect(),
            scales: c
                .units
                .iter()
                .map(|u| vec![[0.0; K]; u.patterns.len()])
                .collect(),
            lanes: [None; K],
            age: 0,
            round: Round::Complete,
            compare_at: settled::FIRST,
            sorted: false,
            complete: false,
            moving: Vec::new(),
            moving_regions: Vec::new(),
            settled: Vec::new(),
            ranges: Vec::new(),
            before: Vec::new(),
        }
    }

    /// Choose what the next round of a large component computes.
    fn schedule(&mut self) {
        self.round = if self.age >= self.compare_at {
            Round::Compared
        } else if self.sorted && !self.complete && self.age + settled::BEFORE < self.compare_at {
            Round::Partial
        } else {
            Round::Complete
        };
        self.complete = false;
    }

    /// After the rows were sorted: whether to make use of it.
    fn sorted(&mut self, component: &Component) {
        let refs =
            |units: &mut dyn Iterator<Item = &Unit>| units.map(|u| u.refs.len()).sum::<usize>();
        let all = refs(&mut component.units.iter());
        let moving = refs(&mut self.moving.iter().map(|m| &m.unit));
        self.sorted = moving * 4 < all * 3;
        self.compare_at = self.age + settled::PERIOD;
        if component.parallel {
            let units = self.moving.iter().map(|m| &m.unit);
            settled::regions(
                units,
                &mut self.moving_regions,
                component.region_units.len(),
            );
        }
    }

    /// Put a sample into a lane, or nothing.
    fn fill(&mut self, k: usize, layout: &Layout, plan: &Plan, sample: Option<usize>) {
        self.lanes[k] = sample.map(|sample| Lane {
            sample,
            rounds: 0,
            last: false,
        });
        let Some(sample) = sample else {
            // Without mass, the lane stays zero.
            self.x.iter_mut().for_each(|x| x[k] = 0.0);
            self.single.iter_mut().for_each(|s| s[k] = 0.0);
            return;
        };
        let c = &layout.component;
        let reads = &plan.counts[sample];
        for (x, (&t, &inverse)) in self.x.iter_mut().zip(c.targets.iter().zip(&c.inverse)) {
            x[k] = (plan.start(sample, t) * inverse) as Real;
        }
        for (s, &at) in self.single.iter_mut().zip(&layout.single) {
            s[k] = reads[at as usize] as Real;
        }
        for (counts, &first) in self.counts.iter_mut().zip(&layout.rows) {
            for (count, &n) in counts.iter_mut().zip(&reads[first..]) {
                count[k] = n;
            }
        }
    }

    /// The first half as wide, with the remaining samples.
    fn narrow<const H: usize>(self) -> State<H> {
        let mut from = [0; H];
        let mut lanes = [None; H];
        let busy = (0..K).filter(|&k| self.lanes[k].is_some());
        for ((from, lane), k) in from.iter_mut().zip(&mut lanes).zip(busy) {
            *from = k;
            *lane = self.lanes[k];
        }
        // Lanes without a sample must be empty, not copies.
        let pick = |v: &Lanes<K>| {
            std::array::from_fn(|h| if lanes[h].is_some() { v[from[h]] } else { 0.0 })
        };
        State {
            x: self.x.iter().map(pick).collect(),
            single: self.single.iter().map(pick).collect(),
            counts: self
                .counts
                .iter()
                .map(|unit| unit.iter().map(|c| from.map(|k| c[k])).collect())
                .collect(),
            scales: self
                .scales
                .iter()
                .map(|unit| vec![[0.0; H]; unit.len()])
                .collect(),
            lanes,
            age: self.age,
            round: Round::Complete,
            compare_at: if self.sorted { 0 } else { self.compare_at },
            sorted: false,
            complete: false,
            moving: Vec::new(),
            moving_regions: Vec::new(),
            settled: Vec::new(),
            ranges: Vec::new(),
            before: Vec::new(),
        }
    }

    /// After a round: note which samples converged or are done, and give
    /// their lanes to the next ones. Returns whether to go on at this width.
    fn turn(
        &mut self,
        changed: [bool; K],
        layout: &Layout,
        plan: &Plan,
        next: &mut std::ops::Range<usize>,
        out: &[team::Shared<f64>],
    ) -> bool {
        let c = &layout.component;
        self.age += 1;
        for k in 0..K {
            let Some(lane) = &mut self.lanes[k] else {
                continue;
            };
            lane.rounds += 1;
            if !lane.last && !changed[k] && lane.rounds > plan.min_rounds + 1 {
                // kallisto's ending: zero tiny abundances, then one more update.
                lane.last = true;
                self.complete = true;
                for (x, &inverse) in self.x.iter_mut().zip(&c.inverse) {
                    if f64::from(x[k]) < ALPHA_LIMIT / 10.0 * inverse {
                        x[k] = 0.0;
                    }
                }
                if lane.rounds < plan.max_iter {
                    continue;
                }
            } else if !lane.last && lane.rounds < plan.max_iter {
                continue;
            }
            let (out, reads) = (&out[lane.sample], &plan.counts[lane.sample]);
            let count = |x: &Lanes<K>, inverse: f64| f64::from(x[k]) / inverse;
            let counts = self.x.iter().zip(&c.inverse);
            let sum: f64 = counts.map(|(x, &inverse)| count(x, inverse)).sum();
            // An update keeps the number of reads, apart from its rounding.
            let whole = if sum > 0.0 {
                layout.total(reads) / sum
            } else {
                1.0
            };
            for ((x, &inverse), &t) in self.x.iter().zip(&c.inverse).zip(&c.targets) {
                // SAFETY: a transcript is in one component, and one thread
                // finishes a sample of it.
                unsafe { out.part(t as usize, 1)[0] = rounded(count(x, inverse) * whole) };
            }
            self.fill(k, layout, plan, next.next());
        }
        let busy = self.lanes.iter().flatten().count();
        busy > K / 2
    }
}

/// The value with 36 binary digits after the first, more than single precision
/// yields. The zeros after them make output files smaller.
fn rounded(value: f64) -> f64 {
    const LAST: u64 = 1 << (f64::MANTISSA_DIGITS - 1 - 36);
    f64::from_bits((value.to_bits() + LAST / 2) & !(LAST - 1))
}

/// Sum the members of every pattern.
#[inline(always)]
pub(super) fn gather<const K: usize>(patterns: &[u32], x: &[Lanes<K>], sums: &mut Vec<Lanes<K>>) {
    sums.clear();
    sums.extend(patterns.iter().map(|&p| {
        let group = &x[(p >> 8) as usize * SPAN..];
        let mut members = p & 255;
        let mut sum = [0.0; K];
        while members != 0 {
            let x = &group[members.trailing_zeros() as usize];
            for k in 0..K {
                sum[k] += x[k];
            }
            members &= members - 1;
        }
        sum
    }));
}

/// Collect every row's `count / denominator` in its patterns' scales.
///
/// # Safety
/// Every reference must be below the number of patterns.
#[inline(always)]
unsafe fn collect<const K: usize>(
    unit: &Unit,
    x: &[Lanes<K>],
    counts: &[[u32; K]],
    sums: &mut Vec<Lanes<K>>,
    scales: &mut [Lanes<K>],
) {
    scales.fill([0.0; K]);
    gather(&unit.patterns, x, sums);
    assert!(scales.len() == sums.len());
    let mut refs = unit.refs.as_slice();
    let mut counts = counts.iter();
    for &(length, rows) in &unit.runs {
        let (run, rest) = refs.split_at(length as usize * rows as usize);
        refs = rest;
        for (row, count) in run.chunks_exact(length as usize).zip(&mut counts) {
            let mut sum = [0.0; K];
            for &r in row {
                // SAFETY: the caller's promise.
                let part = unsafe { sums.get_unchecked(r as usize) };
                for k in 0..K {
                    sum[k] += part[k];
                }
            }
            let scale: Lanes<K> = std::array::from_fn(|k| {
                let scale = count[k] as Real / sum[k];
                if sum[k] > 0.0 { scale } else { 0.0 }
            });
            for &r in row {
                // SAFETY: as above.
                let part = unsafe { scales.get_unchecked_mut(r as usize) };
                for k in 0..K {
                    part[k] += scale[k];
                }
            }
        }
    }
}

/// Add each pattern's scale to its members; `first` is the group at `acc[0]`.
#[inline(always)]
fn scatter<const K: usize>(
    patterns: &[u32],
    scales: &[Lanes<K>],
    first: usize,
    acc: &mut [Lanes<K>],
) {
    for (&p, scale) in patterns.iter().zip(scales) {
        let group = &mut acc[((p >> 8) as usize - first) * SPAN..];
        let mut members = p & 255;
        while members != 0 {
            let acc = &mut group[members.trailing_zeros() as usize];
            for k in 0..K {
                acc[k] += scale[k];
            }
            members &= members - 1;
        }
    }
}

/// Finish the round for some transcripts. Returns the lanes that changed by
/// kallisto's measure.
#[inline(always)]
fn apply<const K: usize>(
    x: &mut [Lanes<K>],
    acc: &[Lanes<K>],
    single: &[Lanes<K>],
    inverse: &[f64],
) -> [bool; K] {
    let mut changed = [0u32; K];
    for (((x, acc), single), &inverse) in x.iter_mut().zip(acc).zip(single).zip(inverse) {
        let inverse = inverse as Real;
        let limit = ALPHA_CHANGE_LIMIT as Real * inverse;
        for k in 0..K {
            let new = (single[k] + x[k] * acc[k]) * inverse;
            let change = (new - x[k]).abs();
            changed[k] |= u32::from((new > limit) & (change > ALPHA_CHANGE as Real * new));
            x[k] = if new < VANISHED { 0.0 } else { new };
        }
    }
    changed.map(|c| c != 0)
}

/// Rounds of one component by this thread.
fn alone<const K: usize>(
    state: &mut State<K>,
    layout: &Layout,
    plan: &Plan,
    next: &mut std::ops::Range<usize>,
    out: &[team::Shared<f64>],
) {
    let c = &layout.component;
    let mut acc = vec![[0.0; K]; c.targets.len().next_multiple_of(SPAN)];
    let mut sums = Vec::new();
    // SAFETY of all calls: `pack` and `select` keep references below the
    // number of patterns.
    loop {
        if state.round == Round::Partial {
            acc[..state.settled.len()].copy_from_slice(&state.settled);
            for m in &mut state.moving {
                unsafe { collect(&m.unit, &state.x, &m.counts, &mut sums, &mut m.scales) };
                scatter(&m.unit.patterns, &m.scales, 0, &mut acc);
            }
        } else {
            acc.fill([0.0; K]);
            let units = c.units.iter().zip(&state.counts);
            for ((unit, counts), scales) in units.zip(&mut state.scales) {
                unsafe { collect(unit, &state.x, counts, &mut sums, scales) };
                scatter(&unit.patterns, scales, 0, &mut acc);
            }
        }
        let compared = state.round == Round::Compared;
        if compared {
            state.before.clone_from(&state.x);
        }
        let changed = apply(&mut state.x, &acc, &state.single, &c.inverse);
        if !state.turn(changed, layout, plan, next, out) {
            return;
        }
        if !layout.settles() {
            continue;
        }
        if compared {
            state.moving.resize_with(c.units.len(), Default::default);
            acc.fill([0.0; K]);
            for ((unit, counts), m) in c.units.iter().zip(&state.counts).zip(&mut state.moving) {
                m.select(unit, counts, &state.before, &state.x);
                scatter(&unit.patterns, &m.settled, 0, &mut acc);
            }
            state.settled.clear();
            state.settled.extend_from_slice(&acc[..state.x.len()]);
            state.sorted(c);
        }
        state.schedule();
    }
}

/// Rounds of one component by all threads of the pool together.
fn together<const K: usize>(
    state: &mut State<K>,
    layout: &Layout,
    plan: &Plan,
    next: &mut std::ops::Range<usize>,
    out: &[team::Shared<f64>],
) {
    let c = &layout.component;
    let members = rayon::current_num_threads();
    let barrier = team::Barrier::new(members);
    let unit_claims = team::Claims::new(c.units.len(), members);
    let region_claims = team::Claims::new(c.region_units.len(), members);
    let changed: [AtomicBool; K] = std::array::from_fn(|_| AtomicBool::new(false));
    let stop = AtomicBool::new(false);
    let turn = team::Shared::new(std::slice::from_mut(next));
    let shared = team::Shared::new(std::slice::from_mut(state));
    rayon::broadcast(|context| {
        let member = context.index();
        let team = barrier.join();
        let mut sums = Vec::new();
        // Add the scales of a region's patterns to its transcripts.
        let add = |region: usize,
                   region_units: &[Vec<(u32, u32)>],
                   unit: &dyn Fn(usize) -> (*const Unit, *const Vec<Lanes<K>>),
                   acc: &mut [Lanes<K>]| {
            for &(at, start) in &region_units[region] {
                let (patterns, scales) = unit(at as usize);
                // SAFETY: units and scales are not written in this phase.
                let (patterns, scales) = unsafe { (&(*patterns).patterns, &*scales) };
                let patterns = &patterns[start as usize..];
                let end = (((region + 1) * REGION) as u32) << 8;
                let len = patterns.partition_point(|&p| p < end);
                scatter(
                    &patterns[..len],
                    &scales[start as usize..],
                    region * REGION,
                    acc,
                );
            }
        };
        while !stop.load(Ordering::Relaxed) {
            // SAFETY: the state changes only between phases, or in parts
            // claimed once.
            let state = unsafe { &shared.all()[0] };
            let round = state.round;
            let moving = team::Shared::of(&state.moving);
            let scales = team::Shared::of(&state.scales);
            unit_claims.each(member, |unit| unsafe {
                if round == Round::Partial {
                    let m = &mut moving.part(unit, 1)[0];
                    collect(&m.unit, &state.x, &m.counts, &mut sums, &mut m.scales);
                } else {
                    let scales = &mut scales.part(unit, 1)[0];
                    let counts = &state.counts[unit];
                    collect(&c.units[unit], &state.x, counts, &mut sums, scales);
                }
            });
            team.wait(|| unit_claims.reset());
            let x = team::Shared::of(&state.x);
            let before = team::Shared::of(&state.before);
            region_claims.each(member, |region| {
                let at = region * REGION * SPAN;
                // SAFETY: regions are claimed once, and `x` is not read
                // otherwise in this phase.
                let x = unsafe { x.part(region, REGION * SPAN) };
                let mut acc = [[0.0; K]; REGION * SPAN];
                let (single, inverse) = (&state.single[at..], &c.inverse[at..]);
                let mut moved = [false; K];
                if round == Round::Partial {
                    let ranges = &state.ranges[region];
                    let ranges = ranges.iter().map(|&(a, b)| usize::from(a)..usize::from(b));
                    for range in ranges.clone() {
                        acc[range.clone()].copy_from_slice(&state.settled[at..][range]);
                    }
                    let unit = |u: usize| {
                        let m = &state.moving[u];
                        (&raw const m.unit, &raw const m.scales)
                    };
                    add(region, &state.moving_regions, &unit, &mut acc);
                    for range in ranges {
                        let x = &mut x[range.clone()];
                        let some = apply(
                            x,
                            &acc[range.clone()],
                            &single[range.clone()],
                            &inverse[range],
                        );
                        moved
                            .iter_mut()
                            .zip(some)
                            .for_each(|(all, some)| *all |= some);
                    }
                } else {
                    let unit = |u: usize| (&raw const c.units[u], &raw const state.scales[u]);
                    add(region, &c.region_units, &unit, &mut acc);
                    if round == Round::Compared {
                        // SAFETY: as for `x`.
                        unsafe { before.part(region, REGION * SPAN) }.copy_from_slice(x);
                    }
                    moved = apply(x, &acc, single, inverse);
                }
                for (changed, moved) in changed.iter().zip(moved) {
                    if moved {
                        changed.store(true, Ordering::Relaxed);
                    }
                }
            });
            team.wait(|| {
                region_claims.reset();
                let moved = std::array::from_fn(|k| changed[k].swap(false, Ordering::Relaxed));
                // SAFETY: the other members wait.
                let (state, next) = unsafe { (&mut shared.part(0, 1)[0], &mut turn.part(0, 1)[0]) };
                if !state.turn(moved, layout, plan, next, out) {
                    stop.store(true, Ordering::Relaxed);
                }
                if round != Round::Compared {
                    state.schedule();
                    if state.round == Round::Compared {
                        state.before.resize(state.x.len(), [0.0; K]);
                        state.settled.resize(state.x.len(), [0.0; K]);
                        state.moving.resize_with(c.units.len(), Default::default);
                        state.ranges.resize(c.region_units.len(), Vec::new());
                    }
                }
            });
            if round != Round::Compared || stop.load(Ordering::Relaxed) {
                continue;
            }
            // SAFETY: as at the start of the round.
            let state = unsafe { &shared.all()[0] };
            let moving = team::Shared::of(&state.moving);
            unit_claims.each(member, |unit| {
                // SAFETY: units are claimed once.
                let m = unsafe { &mut moving.part(unit, 1)[0] };
                m.select(&c.units[unit], &state.counts[unit], &state.before, &state.x);
            });
            team.wait(|| {
                unit_claims.reset();
                // SAFETY: the other members wait.
                let state = unsafe { &mut shared.part(0, 1)[0] };
                state.sorted(c);
                state.schedule();
            });
            let settled = team::Shared::of(&state.settled);
            let ranges = team::Shared::of(&state.ranges);
            region_claims.each(member, |region| {
                // SAFETY: regions are claimed once.
                let (settled, ranges) = unsafe {
                    let ranges = &mut ranges.part(region, 1)[0];
                    (settled.part(region, REGION * SPAN), ranges)
                };
                let mut rows = [false; REGION];
                for &(unit, start) in &state.moving_regions[region] {
                    let patterns = &state.moving[unit as usize].unit.patterns[start as usize..];
                    let groups = patterns.iter().map(|&p| (p >> 8) as usize);
                    let here = groups.take_while(|group| group / REGION == region);
                    here.for_each(|group| rows[group % REGION] = true);
                }
                let part = region * REGION * SPAN..region * REGION * SPAN + settled.len();
                let (before, x) = (&state.before[part.clone()], &state.x[part.clone()]);
                settled::moving_ranges(&rows, before, x, &c.inverse[part], ranges);
                let mut acc = [[0.0; K]; REGION * SPAN];
                let unit = |u: usize| (&raw const c.units[u], &raw const state.moving[u].settled);
                add(region, &c.region_units, &unit, &mut acc);
                settled.copy_from_slice(&acc[..settled.len()]);
            });
            team.wait(|| region_claims.reset());
        }
    });
}

/// All samples of one component.
fn run(layout: &Layout, plan: &Plan, out: &[team::Shared<f64>]) {
    fn at<const K: usize>(
        mut state: State<K>,
        layout: &Layout,
        plan: &Plan,
        next: &mut std::ops::Range<usize>,
        out: &[team::Shared<f64>],
    ) -> Option<State<K>> {
        if layout.component.parallel {
            together(&mut state, layout, plan, next, out);
        } else {
            alone(&mut state, layout, plan, next, out);
        }
        state.lanes.iter().any(Option::is_some).then_some(state)
    }
    fn full<const K: usize>(
        layout: &Layout,
        plan: &Plan,
        next: &mut std::ops::Range<usize>,
    ) -> State<K> {
        let mut state = State::new(layout);
        for k in 0..K {
            state.fill(k, layout, plan, next.next());
        }
        state
    }
    macro_rules! from {
        ($next:ident; $first:literal $($narrower:literal)*) => {{
            let state = at(full::<$first>(layout, plan, $next), layout, plan, $next, out);
            from!(@ $next state; $($narrower)*)
        }};
        (@ $next:ident $state:ident; $half:literal $($narrower:literal)*) => {{
            let state = $state.and_then(|s| at(settle::<_, $half>(s), layout, plan, $next, out));
            from!(@ $next state; $($narrower)*)
        }};
        (@ $next:ident $state:ident;) => { debug_assert!($state.is_none()) };
    }
    fn settle<const K: usize, const H: usize>(state: State<K>) -> State<H> {
        state.narrow()
    }
    let samples = plan.counts.len();
    let mut start = 0;
    while start < samples {
        // Rows settle together if samples start together, which counts in a
        // large component. In others, a lane goes on with the next sample.
        // A row moves if it does so in any lane, and the lanes of a very large
        // component do not fit the cache: fewer are faster there.
        let most = if layout.component.parallel { 8 } else { 16 };
        let width = (1 << (samples - start).ilog2()).min(most);
        let end = if layout.settles() {
            start + width
        } else {
            samples
        };
        let next = &mut (start..end);
        match width {
            16 => from!(next; 16 8 4 2 1),
            8 => from!(next; 8 4 2 1),
            4 => from!(next; 4 2 1),
            2 => from!(next; 2 1),
            _ => from!(next; 1),
        }
        start = end;
    }
}

/// The components of an input and the order of its classes in the samples.
struct Layouts {
    /// Largest first.
    items: Vec<Layout>,
    /// The input's number of each class.
    #[cfg(test)]
    classes: Vec<u32>,
    /// Transcripts of the first classes, which have no other.
    single: Vec<u32>,
    /// Reads of each class.
    reads: Vec<u32>,
}

impl Layouts {
    /// The order of the classes does not depend on the input's: those of one
    /// transcript come first, then the rows of each component as stored.
    fn new(input: &EcCountsInput, eff_lens: &[f64]) -> Self {
        let (mut components, _) = build(input, eff_lens, 0.0, true, true);
        components
            .par_iter_mut()
            .flat_map(|c| &mut c.units)
            .for_each(sort_by_size);
        let mut own: Vec<(u32, u32)> = input
            .ec_list
            .classes
            .iter()
            .zip(&input.counts)
            .enumerate()
            .filter(|(_, (ec, count))| ec.len() == 1 && **count > 0)
            .map(|(id, (ec, _))| (ec[0], id as u32))
            .collect();
        own.sort_unstable();
        let mut classes: Vec<u32> = own.iter().map(|&(_, id)| id).collect();
        let mut position = vec![u32::MAX; eff_lens.len()];
        for (at, &(t, _)) in own.iter().enumerate() {
            position[t as usize] = at as u32;
        }
        let mut items: Vec<Layout> = components
            .into_iter()
            .map(|component| {
                let rows = component
                    .units
                    .iter()
                    .map(|unit| {
                        let first = classes.len();
                        classes.extend(&unit.counts);
                        first
                    })
                    .collect();
                let single = component
                    .targets
                    .iter()
                    .map(|&t| position[t as usize])
                    .collect();
                Layout {
                    component,
                    single,
                    rows,
                }
            })
            .collect();
        let empty = classes.len() as u32;
        for layout in &mut items {
            for at in &mut layout.single {
                *at = (*at).min(empty);
            }
        }
        items.sort_by_key(|l| std::cmp::Reverse(l.component.edges));
        Self {
            reads: classes
                .iter()
                .map(|&id| input.counts[id as usize])
                .collect(),
            single: own.iter().map(|&(t, _)| t).collect(),
            items,
            #[cfg(test)]
            classes,
        }
    }
}

/// Resample the reads and estimate the counts of every sample with this
/// engine. Returns the estimated counts of each sample.
pub fn bootstrap_counts_grouped(
    input: &EcCountsInput,
    eff_lens: &[f64],
    bootstrap: BootstrapOptions,
    options: QuantOptions,
    threads: usize,
) -> Result<Vec<Vec<f64>>> {
    check_input(input, eff_lens.len())?;
    if options.max_iter == 0 {
        let start = 1.0 / eff_lens.len() as f64;
        return Ok(vec![vec![start; eff_lens.len()]; bootstrap.samples]);
    }
    // A row must fit one unit's 16-bit references.
    let wide = input.ec_list.classes.iter().any(|ec| ec.len() > 1 << 16);
    if wide || input.counts.len() >= u32::MAX as usize || eff_lens.len() >= 1 << 27 {
        return Err(Error::InvalidFormat(
            "input too large for bootstraps with the grouped EM".into(),
        ));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .map_err(|err| Error::InvalidFormat(format!("failed to build EM thread pool: {err}")))?;
    Ok(pool.install(|| {
        let clock = std::time::Instant::now();
        let layouts = Layouts::new(input, eff_lens);
        let built = clock.elapsed();
        let plan = Plan::new(&layouts, bootstrap, options);
        let sampled = clock.elapsed();
        let mut results: Vec<Vec<f64>> = plan
            .counts
            .par_iter()
            .map(|counts| {
                let mut result = vec![0.0; eff_lens.len()];
                for (&t, &count) in layouts.single.iter().zip(counts) {
                    result[t as usize] = f64::from(count);
                }
                result
            })
            .collect();
        let out: Vec<_> = results.iter_mut().map(|r| team::Shared::new(r)).collect();
        let split = layouts.items.iter().take_while(|l| l.component.parallel);
        let (large, small) = layouts.items.split_at(split.count());
        for layout in large {
            run(layout, &plan, &out);
        }
        let large = clock.elapsed();
        small
            .par_iter()
            .with_max_len(1)
            .for_each(|layout| run(layout, &plan, &out));
        if crate::timing::is_enabled() {
            eprintln!(
                "[bootstrap] samples={} components={} layout={:.4}s sample={:.4}s large={:.4}s small={:.4}s",
                bootstrap.samples,
                layouts.items.len(),
                built.as_secs_f64(),
                (sampled - built).as_secs_f64(),
                (large - sampled).as_secs_f64(),
                (clock.elapsed() - large).as_secs_f64(),
            );
        }
        results
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One sample by the textbook: every component on its own, dense sums.
    fn plain(
        input: &EcCountsInput,
        lengths: &[f64],
        start: impl Fn(u32) -> f64,
        options: QuantOptions,
    ) -> Vec<f64> {
        let mut group: Vec<usize> = (0..lengths.len()).collect();
        for _ in 0..lengths.len() {
            for ec in &input.ec_list.classes {
                let least = ec.iter().map(|&t| group[t as usize]).min().unwrap();
                ec.iter().for_each(|&t| group[t as usize] = least);
            }
        }
        let mut result = vec![0.0; lengths.len()];
        for first in 0..lengths.len() {
            let members: Vec<u32> = (0..lengths.len() as u32)
                .filter(|&t| group[t as usize] == first)
                .collect();
            let rows: Vec<(&[u32], f64)> = input
                .ec_list
                .classes
                .iter()
                .zip(&input.counts)
                .filter(|(ec, _)| group[ec[0] as usize] == first)
                .map(|(ec, &count)| (ec.as_slice(), f64::from(count)))
                .collect();
            let mut alpha: Vec<f64> = (0..lengths.len() as u32).map(&start).collect();
            let update = |alpha: &mut Vec<f64>| {
                let mut new = vec![0.0; lengths.len()];
                for &(ec, count) in &rows {
                    let share = |t: u32| alpha[t as usize] / lengths[t as usize];
                    let sum: f64 = ec.iter().map(|&t| share(t)).sum();
                    if sum > 0.0 {
                        ec.iter()
                            .for_each(|&t| new[t as usize] += count * share(t) / sum);
                    }
                }
                let changed = members.iter().any(|&t| {
                    let (old, new) = (alpha[t as usize], new[t as usize]);
                    new > ALPHA_CHANGE_LIMIT && (new - old).abs() > ALPHA_CHANGE * new
                });
                *alpha = new;
                changed
            };
            let mut rounds = 0;
            while rounds < options.max_iter {
                let changed = update(&mut alpha);
                rounds += 1;
                if !changed && rounds > options.min_rounds + 1 {
                    for a in &mut alpha {
                        *a = if *a < ALPHA_LIMIT / 10.0 { 0.0 } else { *a };
                    }
                    if rounds < options.max_iter {
                        update(&mut alpha);
                    }
                    break;
                }
            }
            members
                .iter()
                .for_each(|&t| result[t as usize] = alpha[t as usize]);
        }
        result
    }

    /// The resampled input behind a sample's counts.
    fn resampled(input: &EcCountsInput, layouts: &Layouts, counts: &[u32]) -> EcCountsInput {
        let mut sample = vec![0; input.counts.len()];
        for (&id, &count) in layouts.classes.iter().zip(counts) {
            sample[id as usize] = count;
        }
        EcCountsInput {
            ec_list: EcList {
                classes: input.ec_list.classes.clone(),
            },
            counts: sample,
        }
    }

    #[test]
    fn samples_equal_a_plain_em_at_any_width_and_thread_count() {
        let (input, lengths) = super::super::tests::input(12, 6, 90);
        let lengths: Vec<f64> = lengths.iter().map(|&l| f64::from(l)).collect();
        for start in [BootstrapStart::Random, BootstrapStart::Uniform] {
            for max_iter in [1, 2, 51, 52, 53, 10_000] {
                let options = QuantOptions {
                    max_iter,
                    ..QuantOptions::default()
                };
                for samples in [1, 2, 3, 5, 13] {
                    let bootstrap = BootstrapOptions {
                        samples,
                        seed: 7,
                        start,
                    };
                    let one =
                        bootstrap_counts_grouped(&input, &lengths, bootstrap, options, 1).unwrap();
                    let four =
                        bootstrap_counts_grouped(&input, &lengths, bootstrap, options, 4).unwrap();
                    assert_eq!(one, four);
                    let layouts = Layouts::new(&input, &lengths);
                    let plan = Plan::new(&layouts, bootstrap, options);
                    for (k, got) in one.iter().enumerate() {
                        let sample = resampled(&input, &layouts, &plan.counts[k]);
                        let expected = plain(&sample, &lengths, |t| plan.start(k, t), options);
                        for (t, (a, b)) in got.iter().zip(&expected).enumerate() {
                            assert!(
                                (a - b).abs() < 1e-4 * (1.0 + b),
                                "{start:?} max={max_iter} {k}/{samples} transcript {t}: {a} {b}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_split_component_gives_the_samples_of_the_same_model_on_any_team() {
        let (input, lengths) = super::super::tests::input(900, 60, 14_000);
        let lengths: Vec<f64> = lengths.iter().map(|&l| f64::from(l)).collect();
        let run = |samples, threads| {
            let bootstrap = BootstrapOptions {
                samples,
                seed: 3,
                ..Default::default()
            };
            bootstrap_counts_grouped(
                &input,
                &lengths,
                bootstrap,
                QuantOptions::default(),
                threads,
            )
            .unwrap()
        };
        assert!(Layouts::new(&input, &lengths).items[0].component.parallel);
        let nine = run(9, 1);
        assert_eq!(nine, run(9, 4));
        // Which rows settle depends on the samples that run together. That
        // can move the last round, which matters for few transcripts.
        let three = run(3, 2);
        let pairs = || nine.iter().flatten().zip(three.iter().flatten());
        let differ = pairs().filter(|&(a, b)| (a - b).abs() > 1e-3 * (1.0 + b));
        let differ = differ.count() * 1000 / pairs().count();
        assert!(differ < 10, "{differ} of 1000 values");
        let reads: u32 = input.counts.iter().sum();
        for sample in &nine {
            let total: f64 = sample.iter().sum();
            assert!((total - f64::from(reads)).abs() < 1e-6, "{total} {reads}");
        }
    }

    #[test]
    fn random_starts_show_what_the_reads_cannot_tell_apart() {
        // Two transcripts share all their reads; a third has its own.
        let input = EcCountsInput {
            ec_list: EcList {
                classes: vec![vec![0, 1], vec![2], vec![2, 3]],
            },
            counts: vec![1000, 1000, 0],
        };
        let spread = |start| {
            let bootstrap = BootstrapOptions {
                samples: 40,
                seed: 1,
                start,
            };
            let samples = bootstrap_counts_grouped(
                &input,
                &[500.0; 4],
                bootstrap,
                QuantOptions::default(),
                2,
            )
            .unwrap();
            let deviation = |t: usize| {
                let mean = samples.iter().map(|s| s[t]).sum::<f64>() / 40.0;
                (samples.iter().map(|s| (s[t] - mean).powi(2)).sum::<f64>() / 39.0).sqrt()
            };
            assert!(samples.iter().all(|s| s[3] == 0.0));
            (deviation(0), deviation(2))
        };
        let (uniform, own) = spread(BootstrapStart::Uniform);
        let (random, same) = spread(BootstrapStart::Random);
        // Half the reads, with half of their sampling error, or any share.
        assert!(uniform < 20.0, "{uniform}");
        assert!(random > 200.0, "{random}");
        assert_eq!(own, same);
    }

    #[test]
    fn unusual_bootstraps_are_handled() {
        let run = |classes: Vec<Vec<u32>>, counts: Vec<u32>, samples, max_iter| {
            let input = EcCountsInput {
                ec_list: EcList { classes },
                counts,
            };
            let bootstrap = BootstrapOptions {
                samples,
                ..Default::default()
            };
            let options = QuantOptions {
                max_iter,
                ..QuantOptions::default()
            };
            bootstrap_counts_grouped(&input, &[500.0, 600.0, 700.0], bootstrap, options, 2)
        };
        assert!(run(vec![vec![0]], vec![3], 0, 100).unwrap().is_empty());
        assert_eq!(run(vec![], vec![], 2, 100).unwrap(), vec![[0.0; 3]; 2]);
        assert_eq!(run(vec![vec![0, 1]], vec![0], 1, 100).unwrap(), [[0.0; 3]]);
        assert_eq!(
            run(vec![vec![1]], vec![9], 1, 100).unwrap(),
            [[0.0, 9.0, 0.0]]
        );
        // As the other engines: no update leaves the starting point.
        let start = 1.0 / 3.0;
        assert_eq!(run(vec![vec![0, 1]], vec![5], 1, 0).unwrap(), [[start; 3]]);
        assert!(run(vec![vec![0]], vec![], 1, 100).is_err());
    }
}
