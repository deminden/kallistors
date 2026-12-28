//! Bootstrap samples of the default EM.
//!
//! All samples share one read-only layout of the components. Several samples
//! of a component run side by side in the lanes of a vector: they read the
//! same references once, and their arithmetic is that of one sample alone. A
//! component stops for each sample when it has converged there, and the lane
//! goes on with the next sample.

use super::*;
use crate::quant::bootstrap::SplitMix64;

mod lanes;
mod resample;
mod settled;
mod state;
#[cfg(test)]
mod tests;

use resample::Resampler;
use state::{State, alone, together};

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
