//! Rounds of a very large component by all threads of the pool.
//!
//! A round has phases, in which every thread takes units of rows or regions
//! of transcripts. Between phases the threads wait for each other, and the
//! last one does what needs the whole state.

use std::sync::atomic::{AtomicBool, Ordering};

use super::lanes::{Lanes, Mask, apply, apply_groups, collect, keep, scatter};
use super::settled::{Comparison, Moving, Round, moving_groups, unite};
use super::*;

/// Run until at most half of the lanes have a sample.
pub(super) fn together<const K: usize>(
    state: &mut State<K>,
    task: Task<'_>,
    next: &mut Range<usize>,
) {
    let members = rayon::current_num_threads();
    let component = &task.layout.component;
    let phases = Phases {
        component,
        units: team::Claims::new(component.units.len(), members),
        regions: team::Claims::new(component.region_units.len(), members),
        changed: std::array::from_fn(|_| AtomicBool::new(false)),
    };
    state.schedule(component);
    let mut lead = Lead {
        view: View::new(state),
        done: false,
        state,
        next,
        task,
    };
    let lead = team::Shared::new(std::slice::from_mut(&mut lead));
    let barrier = team::Barrier::new(members);
    rayon::broadcast(|context| {
        let member = context.index();
        let team = barrier.join();
        let mut sums = Vec::new();
        let mut comparison = Comparison::default();
        // SAFETY of both: only the last member that waits changes anything.
        let look = || unsafe { (lead.all()[0].view, lead.all()[0].done) };
        let leading = || unsafe { &mut lead.part(0, 1)[0] };
        loop {
            let (view, done) = look();
            if done {
                break;
            }
            phases.collect(member, view, &mut sums);
            team.wait(|| phases.units.reset());
            phases.update(member, view);
            if view.round == Round::Compared {
                team.wait(|| phases.regions.reset());
                phases.select(member, view, &mut comparison);
                team.wait(|| {
                    phases.units.reset();
                    leading().sorted();
                });
                phases.settle(member, look().0);
            }
            team.wait(|| {
                phases.regions.reset();
                leading().turn(phases.take_changed());
            });
        }
    });
}

/// What only one member uses at a time.
struct Lead<'a, const K: usize> {
    state: &'a mut State<K>,
    task: Task<'a>,
    next: &'a mut Range<usize>,
    view: View<K>,
    done: bool,
}

impl<const K: usize> Lead<'_, K> {
    fn turn(&mut self, changed: [bool; K]) {
        self.done = !self.state.turn(changed, self.task, self.next);
        self.state.schedule(&self.task.layout.component);
        self.view = View::new(self.state);
    }

    fn sorted(&mut self) {
        self.state.settling.sorted(&self.task.layout.component);
        self.view = View::new(self.state);
    }
}

/// The parts of a state that members share during the phases. It is made anew
/// whenever the state was used as a whole.
#[derive(Clone, Copy)]
struct View<const K: usize> {
    round: Round,
    /// Lanes that need one more update.
    last: [bool; K],
    x: team::Shared<Lanes<K>>,
    single: team::Shared<Lanes<K>>,
    counts: team::Shared<Vec<[u32; K]>>,
    scales: team::Shared<Vec<Lanes<K>>>,
    before: team::Shared<Lanes<K>>,
    settled: team::Shared<Lanes<K>>,
    moving: team::Shared<Moving<K>>,
    moving_regions: team::Shared<Vec<(u32, u32)>>,
    groups: team::Shared<Vec<(u16, Mask<K>)>>,
}

impl<const K: usize> View<K> {
    fn new(state: &mut State<K>) -> Self {
        let last = state.last();
        let settling = &mut state.settling;
        Self {
            round: settling.round,
            last,
            x: team::Shared::new(&mut state.x),
            single: team::Shared::new(&mut state.single),
            counts: team::Shared::new(&mut state.counts),
            scales: team::Shared::new(&mut state.scales),
            before: team::Shared::new(&mut settling.before),
            settled: team::Shared::new(&mut settling.settled),
            moving: team::Shared::new(&mut settling.moving),
            moving_regions: team::Shared::new(&mut settling.moving_regions),
            groups: team::Shared::new(&mut settling.groups),
        }
    }
}

/// The phases of a round. In all of them, SAFETY rests on this: units and
/// regions are claimed once per phase, a member writes only to what belongs to
/// its unit or region, and nobody reads that in the same phase.
struct Phases<'a, const K: usize> {
    component: &'a Component,
    units: team::Claims,
    regions: team::Claims,
    /// Lanes in which a transcript of any region changed.
    changed: [AtomicBool; K],
}

impl<const K: usize> Phases<'_, K> {
    /// Compute the scales of each unit's patterns from `x`.
    fn collect(&self, member: usize, view: View<K>, sums: &mut Vec<Lanes<K>>) {
        // SAFETY: see `Phases`; `x` and `counts` are only read. `pack` and
        // `select` keep references below the number of patterns.
        self.units.each(member, |unit| unsafe {
            let x = view.x.all();
            if view.round == Round::Partial {
                let m = &mut view.moving.part(unit, 1)[0];
                collect(&m.unit, x, &m.counts, sums, &mut m.scales);
            } else {
                let scales = &mut view.scales.part(unit, 1)[0];
                let counts = &view.counts.all()[unit];
                collect(&self.component.units[unit], x, counts, sums, scales);
            }
        });
    }

    /// Update `x` in each region from the scales.
    fn update(&self, member: usize, view: View<K>) {
        self.regions.each(member, |region| {
            let mut acc = [[0.0; K]; REGION * SPAN];
            // SAFETY: see `Phases`; the scales are only read.
            let (x, single) = unsafe {
                let single = &view.single.all()[region * REGION * SPAN..];
                (view.x.part(region, REGION * SPAN), single)
            };
            let inverse = &self.component.inverse[region * REGION * SPAN..];
            let changed = if view.round == Round::Partial {
                self.update_moving(region, view, x, &mut acc)
            } else {
                // SAFETY: as above.
                let scales = unsafe { view.scales.all() };
                let units = &self.component.units;
                let of = |u: usize| (units[u].patterns.as_slice(), scales[u].as_slice());
                add_region(region, &self.component.region_units[region], of, &mut acc);
                if view.round == Round::Compared {
                    // SAFETY: as above.
                    unsafe { view.before.part(region, REGION * SPAN) }.copy_from_slice(x);
                }
                let before = (view.round == Round::Last).then(|| x.to_vec());
                let changed = apply(x, &acc, single, inverse);
                if let Some(before) = before {
                    keep(x, &before, view.last.map(|last| !last));
                }
                changed
            };
            for (all, changed) in self.changed.iter().zip(changed) {
                if changed {
                    all.store(true, Ordering::Relaxed);
                }
            }
        });
    }

    /// As `update`, for the transcripts of a region that are not settled.
    fn update_moving(
        &self,
        region: usize,
        view: View<K>,
        x: &mut [Lanes<K>],
        acc: &mut [Lanes<K>; REGION * SPAN],
    ) -> [bool; K] {
        let first = region * REGION * SPAN;
        // SAFETY: see `Phases`; all of these are only read.
        let (moving, regions, groups, settled, single) = unsafe {
            (
                view.moving.all(),
                view.moving_regions.all(),
                &view.groups.all()[region],
                &view.settled.all()[first..],
                &view.single.all()[first..],
            )
        };
        let of = |u: usize| {
            let m = &moving[u];
            (m.unit.patterns.as_slice(), m.scales.as_slice())
        };
        add_region(region, &regions[region], of, acc);
        apply_groups(
            groups,
            x,
            [settled, acc],
            single,
            &self.component.inverse[first..],
        )
    }

    /// The lanes that changed in this round. The next one starts without any.
    fn take_changed(&self) -> [bool; K] {
        std::array::from_fn(|k| self.changed[k].swap(false, Ordering::Relaxed))
    }

    /// Find the settled rows of each unit.
    fn select(&self, member: usize, view: View<K>, comparison: &mut Comparison<K>) {
        // SAFETY: see `Phases`; the rest is only read.
        self.units.each(member, |unit| unsafe {
            let m = &mut view.moving.part(unit, 1)[0];
            let counts = &view.counts.all()[unit];
            let (before, x) = (view.before.all(), view.x.all());
            m.select(&self.component.units[unit], counts, before, x, comparison);
        });
    }

    /// Find the settled transcripts of each region and what settled rows add.
    fn settle(&self, member: usize, view: View<K>) {
        self.regions.each(member, |region| {
            // SAFETY: see `Phases`; the rest is only read.
            let (settled, groups, moving, regions) = unsafe {
                (
                    view.settled.part(region, REGION * SPAN),
                    &mut view.groups.part(region, 1)[0],
                    view.moving.all(),
                    view.moving_regions.all(),
                )
            };
            let mut rows = [[0; K]; REGION];
            for &(unit, start) in &regions[region] {
                let m = &moving[unit as usize];
                let start = start as usize;
                for (&p, lanes) in m.unit.patterns[start..].iter().zip(&m.lanes[start..]) {
                    let group = (p >> 8) as usize;
                    if group / REGION != region {
                        break;
                    }
                    unite(&mut rows[group % REGION], lanes);
                }
            }
            let part = region * REGION * SPAN..region * REGION * SPAN + settled.len();
            // SAFETY: both are only read.
            let (before, x) = unsafe {
                (
                    &view.before.all()[part.clone()],
                    &view.x.all()[part.clone()],
                )
            };
            moving_groups(&rows, before, x, &self.component.inverse[part], groups);
            let mut acc = [[0.0; K]; REGION * SPAN];
            let units = &self.component.units;
            let of = |u: usize| (units[u].patterns.as_slice(), moving[u].settled.as_slice());
            add_region(region, &self.component.region_units[region], of, &mut acc);
            settled.copy_from_slice(&acc[..settled.len()]);
        });
    }
}

/// Add the scales of a region's patterns to its transcripts. `units` tells
/// where the region starts in each unit, `of` gives a unit's patterns and
/// their scales.
fn add_region<'a, const K: usize>(
    region: usize,
    units: &[(u32, u32)],
    of: impl Fn(usize) -> (&'a [u32], &'a [Lanes<K>]),
    acc: &mut [Lanes<K>],
) {
    let end = (((region + 1) * REGION) as u32) << 8;
    for &(unit, start) in units {
        let (patterns, scales) = of(unit as usize);
        let (patterns, scales) = (&patterns[start as usize..], &scales[start as usize..]);
        let len = patterns.partition_point(|&p| p < end);
        scatter(&patterns[..len], scales, region * REGION, acc);
    }
}
