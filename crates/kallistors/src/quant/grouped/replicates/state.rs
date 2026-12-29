//! Several samples of a component, one in each lane.

use super::lanes::{Lanes, Real};
use super::settled::{Round, Settling};
use super::*;

/// `K` samples of one component.
pub(super) struct State<const K: usize> {
    /// Abundance over length.
    pub(super) x: Vec<Lanes<K>>,
    /// Reads of each transcript's own class.
    pub(super) single: Vec<Lanes<K>>,
    /// Reads of each unit's rows.
    pub(super) counts: Vec<Vec<[u32; K]>>,
    /// Scales of each unit's patterns.
    pub(super) scales: Vec<Vec<Lanes<K>>>,
    pub(super) settling: Settling<K>,
    lanes: [Option<Lane>; K],
}

#[derive(Clone, Copy)]
struct Lane {
    sample: usize,
    rounds: usize,
    /// The next update is the last.
    last: bool,
}

impl<const K: usize> State<K> {
    /// The next samples in all lanes.
    pub(super) fn new(task: Task<'_>, next: &mut Range<usize>) -> Self {
        let c = &task.layout.component;
        let mut state = Self {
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
            settling: Settling::new(),
            lanes: [None; K],
        };
        for k in 0..K {
            state.fill(k, task, next.next());
        }
        state
    }

    /// Whether any sample is left.
    pub(super) fn busy(&self) -> bool {
        self.lanes.iter().any(Option::is_some)
    }

    /// Put a sample into a lane, or nothing.
    fn fill(&mut self, k: usize, task: Task<'_>, sample: Option<usize>) {
        let Task { layout, plan, .. } = task;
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

    /// The remaining samples, half as many lanes.
    pub(super) fn narrow<const H: usize>(self) -> State<H> {
        let mut busy = (0..K).filter(|&k| self.lanes[k].is_some());
        let from: [Option<usize>; H] = std::array::from_fn(|_| busy.next());
        // Lanes without a sample must be empty, not copies.
        let pick = |v: &Lanes<K>| from.map(|k| k.map_or(0.0, |k| v[k]));
        let counts = self.counts.iter();
        State {
            x: self.x.iter().map(pick).collect(),
            single: self.single.iter().map(pick).collect(),
            counts: counts
                .map(|unit| {
                    let pick = |n: &[u32; K]| from.map(|k| k.map_or(0, |k| n[k]));
                    unit.iter().map(pick).collect()
                })
                .collect(),
            scales: self
                .scales
                .iter()
                .map(|unit| vec![[0.0; H]; unit.len()])
                .collect(),
            settling: self.settling.narrow(from),
            lanes: from.map(|k| self.lanes[k?]),
        }
    }

    /// Choose what the next round of a large component computes.
    pub(super) fn schedule(&mut self, component: &Component) {
        let last = self.last().contains(&true);
        self.settling.schedule(component, last);
    }

    /// Lanes that need one more update.
    pub(super) fn last(&self) -> [bool; K] {
        self.lanes.map(|lane| lane.is_some_and(|lane| lane.last))
    }

    /// After a round: note which samples converged or are done, and give
    /// their lanes to the next ones. Returns whether to go on at this width.
    pub(super) fn turn(
        &mut self,
        changed: [bool; K],
        task: Task<'_>,
        next: &mut Range<usize>,
    ) -> bool {
        let Task { layout, plan, .. } = task;
        let waiting = self.settling.round == Round::Last;
        self.settling.age += usize::from(!waiting);
        for (k, changed) in changed.into_iter().enumerate() {
            let Some(lane) = &mut self.lanes[k] else {
                continue;
            };
            if waiting && !lane.last {
                continue;
            }
            lane.rounds += 1;
            let converged = !changed && lane.rounds > plan.min_rounds + 1;
            let done = lane.last || lane.rounds >= plan.max_iter;
            if converged && !lane.last {
                // kallisto's ending: zero tiny abundances, then one more update.
                lane.last = true;
                self.zero_tiny(k, layout);
            }
            if done {
                self.finish(k, task);
                self.fill(k, task, next.next());
            }
        }
        self.lanes.iter().flatten().count() > K / 2
    }

    fn zero_tiny(&mut self, k: usize, layout: &Layout) {
        for (x, &inverse) in self.x.iter_mut().zip(&layout.component.inverse) {
            if f64::from(x[k]) < ALPHA_LIMIT / 10.0 * inverse {
                x[k] = 0.0;
            }
        }
    }

    /// Write the estimated counts of the sample in a lane.
    fn finish(&self, k: usize, Task { layout, plan, out }: Task<'_>) {
        let Some(Lane { sample, .. }) = self.lanes[k] else {
            return;
        };
        let c = &layout.component;
        let counts = self
            .x
            .iter()
            .zip(&c.inverse)
            .map(|(x, &inverse)| f64::from(x[k]) / inverse);
        let sum: f64 = counts.clone().sum();
        // An update keeps the number of reads, apart from its rounding.
        let whole = if sum > 0.0 {
            layout.total(&plan.counts[sample]) / sum
        } else {
            1.0
        };
        for (count, &t) in counts.zip(&c.targets) {
            // SAFETY: a transcript is in one component, and one thread finishes
            // a sample of it.
            unsafe { out[sample].part(t as usize, 1)[0] = rounded(count * whole) };
        }
    }
}

/// The value with 36 binary digits after the first, more than single precision
/// yields. The zeros after them make output files smaller.
fn rounded(value: f64) -> f64 {
    const LAST: u64 = 1 << (f64::MANTISSA_DIGITS - 1 - 36);
    f64::from_bits((value.to_bits() + LAST / 2) & !(LAST - 1))
}
