//! Multinomial samples of read counts, drawn class by class.
//!
//! Counts of independent Poisson variables are multinomial once their total
//! is known. Slightly fewer reads than needed are drawn that way, and the
//! rest one by one, which leaves the distribution exactly multinomial. This
//! takes one draw per class where drawing reads takes one per read.

use rayon::prelude::*;

use crate::quant::bootstrap::SplitMix64;

/// Classes drawn from one stream of random numbers.
const BLOCK: usize = 1 << 14;
/// Reads left for single draws, in standard deviations of the total. Drawing
/// too many is then practically impossible; it is noticed and repeated.
const MARGIN: f64 = 6.0;
/// Means up to this are drawn by inversion.
const SMALL: f64 = 12.0;

pub(super) struct Resampler<'a> {
    reads: &'a [u32],
    /// Reads before each block, and all of them.
    before: Vec<u64>,
    /// Expected share of the reads that is drawn by class.
    share: f64,
    /// `exp(-share * n)` for small counts `n`.
    none: Vec<f64>,
}

impl<'a> Resampler<'a> {
    pub(super) fn new(reads: &'a [u32]) -> Self {
        let mut before = vec![0];
        for block in reads.chunks(BLOCK) {
            let last = before[before.len() - 1];
            before.push(last + block.iter().map(|&n| u64::from(n)).sum::<u64>());
        }
        let total = before[before.len() - 1] as f64;
        let share = (1.0 - MARGIN / total.sqrt()).max(0.0);
        let none = (0..=SMALL as u32)
            .map(|n| (-share * f64::from(n)).exp())
            .collect();
        Self {
            reads,
            before,
            share,
            none,
        }
    }

    /// As many reads as there are, each from a random one.
    pub(super) fn sample(&self, seed: u64) -> Vec<u32> {
        let total = self.before[self.before.len() - 1];
        let mut rng = SplitMix64::new(seed);
        loop {
            let streams = rng.next_u64();
            let mut sample = vec![0; self.reads.len()];
            let drawn: u64 = sample
                .par_chunks_mut(BLOCK)
                .zip(self.reads.par_chunks(BLOCK))
                .enumerate()
                .map(|(block, (sample, reads))| {
                    let mut rng = SplitMix64::new(streams);
                    // Independent streams: each starts from a random state.
                    rng.advance(block as u64);
                    let mut rng = SplitMix64::new(rng.next_u64());
                    let mut drawn = 0;
                    for (sample, &n) in sample.iter_mut().zip(reads) {
                        *sample = self.poisson(&mut rng, n);
                        drawn += u64::from(*sample);
                    }
                    drawn
                })
                .sum();
            let Some(rest) = total.checked_sub(drawn) else {
                continue;
            };
            let mut picks: Vec<u64> = (0..rest).map(|_| below(&mut rng, total)).collect();
            picks.sort_unstable();
            let (mut class, mut end) = (0, u64::from(self.reads.first().copied().unwrap_or(0)));
            for pick in picks {
                // Skip whole blocks, then classes.
                let block = self.before.partition_point(|&b| b <= pick) - 1;
                if block * BLOCK > class {
                    class = block * BLOCK;
                    end = self.before[block] + u64::from(self.reads[class]);
                }
                while end <= pick {
                    class += 1;
                    end += u64::from(self.reads[class]);
                }
                sample[class] += 1;
            }
            return sample;
        }
    }

    /// A Poisson variable with mean `share * n`.
    fn poisson(&self, rng: &mut SplitMix64, n: u32) -> u32 {
        let mean = self.share * f64::from(n);
        if let Some(&none) = self.none.get(n as usize) {
            let mut rest = uniform(rng);
            let (mut k, mut probability) = (0u32, none);
            while rest > probability {
                rest -= probability;
                k += 1;
                probability *= mean / f64::from(k);
                if probability < 1e-20 {
                    break;
                }
            }
            return k;
        }
        transformed_rejection(rng, mean)
    }
}

/// Uniform in (0, 1).
fn uniform(rng: &mut SplitMix64) -> f64 {
    ((rng.next_u64() >> 12) as f64 + 0.5) / (1u64 << 52) as f64
}

/// Uniform in `0..limit`.
fn below(rng: &mut SplitMix64, limit: u64) -> u64 {
    // Lemire's method.
    loop {
        let wide = u128::from(rng.next_u64()) * u128::from(limit);
        if wide as u64 >= limit.wrapping_neg() % limit {
            return (wide >> 64) as u64;
        }
    }
}

/// Hörmann's PTRS algorithm for Poisson variables with a mean of at least 10.
fn transformed_rejection(rng: &mut SplitMix64, mean: f64) -> u32 {
    let b = 0.931 + 2.53 * mean.sqrt();
    let a = -0.059 + 0.02483 * b;
    let inverse_alpha = 1.1239 + 1.1328 / (b - 3.4);
    let v_r = 0.9277 - 3.6224 / (b - 2.0);
    loop {
        let u = uniform(rng) - 0.5;
        let v = uniform(rng);
        let us = 0.5 - u.abs();
        let k = ((2.0 * a / us + b) * u + mean + 0.43).floor();
        if us >= 0.07 && v <= v_r {
            return k as u32;
        }
        if k < 0.0 || (us < 0.013 && v > us) {
            continue;
        }
        let left = (v * inverse_alpha / (a / (us * us) + b)).ln();
        if left <= k * mean.ln() - mean - ln_factorial(k) {
            return k as u32;
        }
    }
}

/// Logarithm of `k!` by Stirling's series.
fn ln_factorial(k: f64) -> f64 {
    if k < 10.0 {
        return (2..=k as u32).map(f64::from).product::<f64>().ln();
    }
    let r = 1.0 / k;
    (k + 0.5) * k.ln() - k
        + 0.918_938_533_204_672_8
        + r * (1.0 / 12.0 - r * r * (1.0 / 360.0 - r * r / 1260.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn samples_have_the_moments_of_a_multinomial() {
        // Both ways to draw, and more than one block.
        let reads: Vec<u32> = [0, 1, 2, 5, 12, 13, 40, 300, 5000]
            .into_iter()
            .chain(std::iter::repeat_n(3, 2 * BLOCK))
            .collect();
        let total: f64 = reads.iter().map(|&n| f64::from(n)).sum();
        let resampler = Resampler::new(&reads);
        const N: usize = 4000;
        let samples: Vec<Vec<u32>> = (0..N as u64).map(|seed| resampler.sample(seed)).collect();
        for sample in &samples {
            assert_eq!(sample.iter().map(|&n| f64::from(n)).sum::<f64>(), total);
        }
        let of = |class: usize| samples.iter().map(move |s| f64::from(s[class]));
        for (class, &n) in reads.iter().enumerate().take(12) {
            let n = f64::from(n);
            let variance = n * (1.0 - n / total);
            let mean = of(class).sum::<f64>() / N as f64;
            let error = (variance / N as f64).sqrt();
            assert!((mean - n).abs() <= 5.0 * error, "mean of {n}: {mean}");
            let spread = of(class).map(|k| (k - n).powi(2)).sum::<f64>() / N as f64;
            // The standard error of a variance, with a Poisson's fourth moment.
            let error = ((2.0 * n * n + n) / N as f64).sqrt();
            assert!(
                (spread - variance).abs() <= 5.0 * error,
                "variance of {n}: {spread}"
            );
        }
        // Classes compete for the same number of reads.
        let covariance = of(8)
            .zip(of(7))
            .map(|(a, b)| (a - 5000.0) * (b - 300.0))
            .sum::<f64>()
            / N as f64;
        let error = (5000.0f64 * 300.0 / N as f64).sqrt();
        assert!((covariance + 5000.0 * 300.0 / total).abs() <= 5.0 * error);
    }

    #[test]
    fn small_and_large_means_follow_the_poisson_distribution() {
        let reads = [7, 25];
        let mut resampler = Resampler::new(&reads);
        resampler.share = 1.0;
        resampler.none = (0..=12).map(|n| (-f64::from(n)).exp()).collect();
        let mut rng = SplitMix64::new(5);
        for mean in reads {
            const N: usize = 400_000;
            let mut seen = [0u32; 80];
            for _ in 0..N {
                seen[resampler.poisson(&mut rng, mean) as usize] += 1;
            }
            let mean = f64::from(mean);
            let (mut chi, mut bins) = (0.0, 0);
            for (k, &seen) in seen.iter().enumerate() {
                let k = k as f64;
                let expected = N as f64 * (k * mean.ln() - mean - ln_factorial(k)).exp();
                if expected > 10.0 {
                    chi += (f64::from(seen) - expected).powi(2) / expected;
                    bins += 1;
                }
            }
            let bins = f64::from(bins);
            assert!(
                chi < bins + 5.0 * (2.0 * bins).sqrt(),
                "{mean}: {chi} {bins}"
            );
        }
    }

    #[test]
    fn few_reads_are_drawn_one_by_one() {
        for reads in [vec![], vec![0, 0], vec![1], vec![0, 3, 0, 2, 0]] {
            let sample = Resampler::new(&reads).sample(9);
            assert_eq!(sample.iter().sum::<u32>(), reads.iter().sum::<u32>());
            assert!(sample.iter().zip(&reads).all(|(&s, &n)| n > 0 || s == 0));
        }
    }
}
