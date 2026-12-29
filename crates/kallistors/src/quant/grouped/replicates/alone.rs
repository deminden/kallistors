//! Rounds of a component by one thread.

use super::lanes::{apply, collect, keep, scatter};
use super::settled::{Comparison, Round};
use super::*;

/// Run until at most half of the lanes have a sample.
pub(super) fn alone<const K: usize>(state: &mut State<K>, task: Task<'_>, next: &mut Range<usize>) {
    let c = &task.layout.component;
    let mut acc = vec![[0.0; K]; c.targets.len().next_multiple_of(SPAN)];
    let mut sums = Vec::new();
    let mut comparison = Comparison::default();
    loop {
        if task.layout.settles() {
            state.schedule(c);
        }
        let round = state.settling.round;
        if round == Round::Partial {
            let settling = &mut state.settling;
            acc[..settling.settled.len()].copy_from_slice(&settling.settled);
            for m in &mut settling.moving {
                // SAFETY: `select` keeps references below the number of patterns.
                unsafe { collect(&m.unit, &state.x, &m.counts, &mut sums, &mut m.scales) };
                scatter(&m.unit.patterns, &m.scales, 0, &mut acc);
            }
        } else {
            acc.fill([0.0; K]);
            let units = c.units.iter().zip(&state.counts);
            for ((unit, counts), scales) in units.zip(&mut state.scales) {
                // SAFETY: `pack` keeps references below the number of patterns.
                unsafe { collect(unit, &state.x, counts, &mut sums, scales) };
                scatter(&unit.patterns, scales, 0, &mut acc);
            }
        }
        if round == Round::Compared {
            state.settling.before.copy_from_slice(&state.x);
        }
        let before = (round == Round::Last).then(|| state.x.clone());
        let changed = apply(&mut state.x, &acc, &state.single, &c.inverse);
        if let Some(before) = before {
            let waiting = state.last().map(|last| !last);
            keep(&mut state.x, &before, waiting);
        }
        if round == Round::Compared {
            let settling = &mut state.settling;
            acc.fill([0.0; K]);
            let units = c.units.iter().zip(&state.counts);
            for ((unit, counts), m) in units.zip(&mut settling.moving) {
                m.select(unit, counts, &settling.before, &state.x, &mut comparison);
                scatter(&unit.patterns, &m.settled, 0, &mut acc);
            }
            let len = settling.settled.len();
            settling.settled.copy_from_slice(&acc[..len]);
            settling.sorted(c);
        }
        if !state.turn(changed, task, next) {
            return;
        }
    }
}
