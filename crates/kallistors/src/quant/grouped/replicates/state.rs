//! Several samples of a component, and their rounds.

use std::sync::atomic::{AtomicBool, Ordering};

use super::lanes::{Lanes, Real, apply, collect, scatter};
use super::settled::{self, Moving};
use super::*;

/// `K` samples of one component.
pub(super) struct State<const K: usize> {
    /// Abundance over length.
    x: Vec<Lanes<K>>,
    single: Vec<Lanes<K>>,
    counts: Vec<Vec<[u32; K]>>,
    scales: Vec<Vec<Lanes<K>>>,
    pub(super) lanes: [Option<Lane>; K],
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
pub(super) struct Lane {
    sample: usize,
    rounds: usize,
    /// The next update is the last.
    last: bool,
}

impl<const K: usize> State<K> {
    pub(super) fn new(layout: &Layout) -> Self {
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
    pub(super) fn fill(&mut self, k: usize, layout: &Layout, plan: &Plan, sample: Option<usize>) {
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
    pub(super) fn narrow<const H: usize>(self) -> State<H> {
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

/// Rounds of one component by this thread.
pub(super) fn alone<const K: usize>(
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
pub(super) fn together<const K: usize>(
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
