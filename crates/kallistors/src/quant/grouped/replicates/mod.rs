//! Bootstrap samples of the default EM.
//!
//! All samples share one read-only layout of the components. Several samples
//! of a component run side by side in the lanes of a vector: they read the
//! same references once, and their arithmetic is that of one sample alone. A
//! component stops for each sample when it has converged there, and the lane
//! goes on with the next sample.

use std::ops::Range;

use super::*;
use crate::quant::bootstrap::SplitMix64;

mod alone;
mod lanes;
mod layout;
mod resample;
mod settled;
mod state;
#[cfg(test)]
mod tests;
mod together;

use alone::alone;
use layout::{Layout, Layouts};
use resample::Resampler;
use state::State;
use together::together;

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
    /// Number of the first sample. A sample is the same whichever others are
    /// drawn with it, so that many can be computed and used in parts.
    pub first: usize,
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
        let (seeds, starts): (Vec<_>, Vec<_>) = (0..bootstrap.first + bootstrap.samples)
            .map(|_| (seeds.next_u64(), seeds.next_u64()))
            .skip(bootstrap.first)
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

/// A component whose samples are wanted.
#[derive(Clone, Copy)]
struct Task<'a> {
    layout: &'a Layout,
    plan: &'a Plan,
    /// Estimated counts of each sample, for all transcripts.
    out: &'a [team::Shared<f64>],
}

impl Task<'_> {
    /// Estimate all samples.
    fn run(self) {
        let samples = self.plan.counts.len();
        // A row moves if it does so in any lane, and the lanes of a very large
        // component do not fit the cache: fewer are faster there.
        let most = if self.layout.component.parallel {
            8
        } else {
            16
        };
        let mut start = 0;
        while start < samples {
            let width = (1 << (samples - start).ilog2()).min(most);
            // Rows settle together if samples start together. Without that, a
            // lane goes on with the next sample.
            let settles = self.layout.settles();
            let end = if settles { start + width } else { samples };
            let next = &mut (start..end);
            match width {
                16 => State::<16>::new(self, next).finish(self, next),
                8 => State::<8>::new(self, next).finish(self, next),
                4 => State::<4>::new(self, next).finish(self, next),
                2 => State::<2>::new(self, next).finish(self, next),
                _ => State::<1>::new(self, next).finish(self, next),
            }
            start = end;
        }
    }

    /// Rounds in `K` lanes until at most half of them are busy. Returns the
    /// state if any is.
    fn rounds<const K: usize>(
        self,
        mut state: State<K>,
        next: &mut Range<usize>,
    ) -> Option<State<K>> {
        if self.layout.component.parallel {
            together(&mut state, self, next);
        } else {
            alone(&mut state, self, next);
        }
        state.busy().then_some(state)
    }
}

/// Estimate the samples in the lanes and the next ones. When the samples run
/// out, those that are left go on in half as many lanes.
trait Finish {
    fn finish(self, task: Task<'_>, next: &mut Range<usize>);
}

impl Finish for State<1> {
    fn finish(self, task: Task<'_>, next: &mut Range<usize>) {
        let left = task.rounds(self, next);
        debug_assert!(left.is_none());
    }
}

macro_rules! halve {
    ($($lanes:literal to $half:literal),*) => {$(
        impl Finish for State<$lanes> {
            fn finish(self, task: Task<'_>, next: &mut Range<usize>) {
                if let Some(state) = task.rounds(self, next) {
                    state.narrow::<$half>().finish(task, next);
                }
            }
        }
    )*};
}
halve!(16 to 8, 8 to 4, 4 to 2, 2 to 1);

/// Resample the reads and estimate the counts of every sample with this
/// engine. Returns the estimated counts of each sample. They do not depend on
/// `threads`, on the order of the classes or on which samples are asked for.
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
    if !fits(input, eff_lens.len()) {
        let BootstrapOptions { first, seed, .. } = bootstrap;
        let end = first + bootstrap.samples;
        let samples = bootstrap_quantify_threaded(input, eff_lens, end, seed, options, threads)?;
        let samples = samples.into_iter().skip(first);
        return Ok(samples.map(|s| s.est_counts).collect());
    }
    Ok(thread_pool(threads)?.install(|| {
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
        let run = |layout| {
            let (plan, out) = (&plan, out.as_slice());
            Task { layout, plan, out }.run();
        };
        let split = layouts.items.iter().take_while(|l| l.component.parallel);
        let (large, small) = layouts.items.split_at(split.count());
        large.iter().for_each(run);
        let large = clock.elapsed();
        small
            .par_iter()
            .with_max_len(1)
            .for_each(run);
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
