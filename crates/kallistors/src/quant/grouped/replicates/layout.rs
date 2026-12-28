//! Components as bootstrap samples use them, and the order of the classes.

use super::*;

/// A component and where its classes stand in a sample's counts.
pub(super) struct Layout {
    pub(super) component: Component,
    /// Position of each transcript's own class; the last position is empty.
    pub(super) single: Vec<u32>,
    /// Position of each unit's first row.
    pub(super) rows: Vec<usize>,
}

impl Layout {
    /// Whether it is worth finding settled rows.
    pub(super) fn settles(&self) -> bool {
        self.component.edges >= settled::EDGES
    }

    /// Reads of a sample in this component.
    pub(super) fn total(&self, reads: &[u32]) -> f64 {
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

/// The components of an input and the order of its classes in the samples.
pub(super) struct Layouts {
    /// Largest first.
    pub(super) items: Vec<Layout>,
    /// The input's number of each class.
    #[cfg(test)]
    pub(super) classes: Vec<u32>,
    /// Transcripts of the first classes, which have no other.
    pub(super) single: Vec<u32>,
    /// Reads of each class.
    pub(super) reads: Vec<u32>,
}

impl Layouts {
    /// The order of the classes does not depend on the input's: those of one
    /// transcript come first, then the rows of each component as stored.
    pub(super) fn new(input: &EcCountsInput, eff_lens: &[f64]) -> Self {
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
