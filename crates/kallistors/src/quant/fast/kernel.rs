//! The loops of one EM round, compiled for each instruction set they gain from
//! and chosen when the program runs. All variants add in the same order, so
//! they return the same bits.

use super::{ALPHA_CHANGE, ALPHA_CHANGE_LIMIT, Group, REST};

/// Reads and writes the members of a pattern: bit `i` stands for transcript
/// `i` of the group.
trait Members {
    /// Sum of the members' values.
    ///
    /// # Safety
    /// The processor must support the implementation's instructions.
    unsafe fn sum(group: &Group, members: u32) -> f64;
    /// Add `value` to every member.
    ///
    /// # Safety
    /// As above.
    unsafe fn add(group: &mut Group, members: u32, value: f64);
}

/// The rows of one unit, by length: `(patterns per row, rows)`.
#[derive(Clone, Copy)]
pub(super) struct Rows<'a> {
    pub(super) runs: &'a [(u32, u32)],
    /// Pattern of every row's members, below the number of patterns.
    pub(super) refs: &'a [u16],
    pub(super) counts: &'a [u32],
}

/// Transcripts of one task.
pub(super) struct Targets<'a> {
    pub(super) alpha: &'a mut [f64],
    /// `alpha * inverse` before and after the round.
    pub(super) x: &'a mut [Group],
    pub(super) single: &'a [f64],
    pub(super) inverse: &'a [f64],
}

type Collect = unsafe fn(&[u32], &[Group], Rows<'_>, &mut Vec<f64>, &mut [f64]);
type Scatter = unsafe fn(&[u32], &[f64], usize, &mut [Group]);
type Apply = unsafe fn(Targets<'_>, &[Group]) -> (bool, bool);

/// One compiled variant.
#[derive(Clone, Copy)]
pub(super) struct Kernel {
    collect: Collect,
    scatter: Scatter,
    apply: Apply,
}

impl Kernel {
    /// Collect every row's `count / denominator` in its patterns' `scales`.
    /// `sums` is scratch.
    ///
    /// # Safety
    /// Every value of `rows.refs` must be below `patterns.len()`.
    #[inline]
    pub(super) unsafe fn collect(
        self,
        patterns: &[u32],
        x: &[Group],
        rows: Rows<'_>,
        sums: &mut Vec<f64>,
        scales: &mut [f64],
    ) {
        assert_eq!(patterns.len(), scales.len());
        // SAFETY: a `Kernel` is only made for supported instructions; the
        // references are the caller's promise.
        unsafe { (self.collect)(patterns, x, rows, sums, scales) }
    }

    /// Add each pattern's scale to its members; `first` is the group at `acc[0]`.
    #[inline]
    pub(super) fn scatter(self, patterns: &[u32], scales: &[f64], first: usize, acc: &mut [Group]) {
        // SAFETY: a `Kernel` is only made for supported instructions.
        unsafe { (self.scatter)(patterns, scales, first, acc) }
    }

    /// Finish the round for some transcripts. Returns whether one changed by
    /// kallisto's measure, and whether all of them are at rest.
    #[inline]
    pub(super) fn apply(self, targets: Targets<'_>, acc: &[Group]) -> (bool, bool) {
        // SAFETY: a `Kernel` is only made for supported instructions.
        unsafe { (self.apply)(targets, acc) }
    }
}

#[inline(always)]
unsafe fn collect<M: Members>(
    patterns: &[u32],
    x: &[Group],
    rows: Rows<'_>,
    sums: &mut Vec<f64>,
    scales: &mut [f64],
) {
    scales.fill(0.0);
    sums.resize(patterns.len(), 0.0);
    for (sum, &p) in sums.iter_mut().zip(patterns) {
        // SAFETY: the caller chose supported instructions.
        *sum = unsafe { M::sum(&x[(p >> 8) as usize], p & 255) };
    }
    let (mut refs, mut counts) = (rows.refs, rows.counts);
    for &(length, rows) in rows.runs {
        let (run, rest) = refs.split_at(length as usize * rows as usize);
        refs = rest;
        let (count, rest) = counts.split_at(rows as usize);
        counts = rest;
        macro_rules! fixed {
            ($($n:literal)*) => {
                match length {
                    $($n => {
                        let rows = run.as_chunks::<$n>().0.iter().map(|r| r.as_slice());
                        // SAFETY: the caller's promise about references.
                        unsafe { run_rows(rows, count, sums, scales) }
                    })*
                    _ => {
                        let rows = run.chunks_exact(length as usize);
                        // SAFETY: as above.
                        unsafe { run_rows(rows, count, sums, scales) }
                    }
                }
            };
        }
        fixed!(1 2 3 4 5 6 7 8 9 10 11 12);
    }
}

/// Rows of one length, so that the inner loops never mispredict their end.
///
/// # Safety
/// Every reference must be below the length of `sums` and `scales`.
#[inline(always)]
unsafe fn run_rows<'a>(
    rows: impl Iterator<Item = &'a [u16]>,
    counts: &[u32],
    sums: &[f64],
    scales: &mut [f64],
) {
    for (row, &count) in rows.zip(counts) {
        let (quads, tail) = row.as_chunks::<4>();
        let mut s = [0.0f64; 4];
        for quad in quads {
            for (s, &r) in s.iter_mut().zip(quad) {
                // SAFETY: the caller's promise.
                *s += unsafe { *sums.get_unchecked(r as usize) };
            }
        }
        for (s, &r) in s.iter_mut().zip(tail) {
            // SAFETY: as above.
            *s += unsafe { *sums.get_unchecked(r as usize) };
        }
        let sum = (s[0] + s[1]) + (s[2] + s[3]);
        if sum > 0.0 {
            let scale = f64::from(count) / sum;
            for &r in row {
                // SAFETY: as above.
                unsafe { *scales.get_unchecked_mut(r as usize) += scale };
            }
        }
    }
}

#[inline(always)]
unsafe fn scatter<M: Members>(patterns: &[u32], scales: &[f64], first: usize, acc: &mut [Group]) {
    for (&p, &scale) in patterns.iter().zip(scales) {
        // SAFETY: the caller chose supported instructions.
        unsafe { M::add(&mut acc[(p >> 8) as usize - first], p & 255, scale) };
    }
}

#[inline(always)]
fn apply(targets: Targets<'_>, acc: &[Group]) -> (bool, bool) {
    let (mut changed, mut identical) = (false, true);
    let x = targets.x.as_flattened_mut().as_flattened_mut();
    let acc = acc.as_flattened().as_flattened();
    let fixed = targets.single.iter().zip(targets.inverse);
    for (((alpha, x), &acc), (&single, &inverse)) in
        targets.alpha.iter_mut().zip(x).zip(acc).zip(fixed)
    {
        let new = single + *x * acc;
        let change = (new - *alpha).abs();
        changed |= (new > ALPHA_CHANGE_LIMIT) & (change > ALPHA_CHANGE * new);
        identical &= change <= REST * new;
        *alpha = new;
        *x = new * inverse;
    }
    (changed, identical)
}

/// Compile the loops with extra instructions enabled.
#[cfg(target_arch = "x86_64")]
macro_rules! variant {
    ($name:ident, $features:literal, $members:ty) => {
        mod $name {
            use super::*;

            #[target_feature(enable = $features)]
            unsafe fn collect(
                patterns: &[u32],
                x: &[Group],
                rows: Rows<'_>,
                sums: &mut Vec<f64>,
                scales: &mut [f64],
            ) {
                // SAFETY: the features are enabled; the rest is the caller's.
                unsafe { super::collect::<$members>(patterns, x, rows, sums, scales) }
            }
            #[target_feature(enable = $features)]
            unsafe fn scatter(p: &[u32], scales: &[f64], first: usize, acc: &mut [Group]) {
                // SAFETY: as above.
                unsafe { super::scatter::<$members>(p, scales, first, acc) }
            }
            #[target_feature(enable = $features)]
            unsafe fn apply(targets: Targets<'_>, acc: &[Group]) -> (bool, bool) {
                super::apply(targets, acc)
            }
            pub(super) const KERNEL: Kernel = Kernel {
                collect,
                scatter,
                apply,
            };
        }
    };
}

#[cfg(target_arch = "x86_64")]
variant!(avx2, "avx2", x86::Avx2);

fn collect_baseline(
    patterns: &[u32],
    x: &[Group],
    rows: Rows<'_>,
    sums: &mut Vec<f64>,
    scales: &mut [f64],
) {
    // SAFETY: `Baseline` needs nothing special; the only caller upholds the
    // promise about references.
    unsafe { collect::<Baseline>(patterns, x, rows, sums, scales) }
}
fn scatter_baseline(patterns: &[u32], scales: &[f64], first: usize, acc: &mut [Group]) {
    // SAFETY: as above.
    unsafe { scatter::<Baseline>(patterns, scales, first, acc) }
}
const BASELINE: Kernel = Kernel {
    collect: collect_baseline,
    scatter: scatter_baseline,
    apply: |targets, acc| apply(targets, acc),
};

/// Variants this processor supports, best first.
fn supported() -> Vec<Kernel> {
    #[allow(unused_mut)]
    let mut kernels = vec![BASELINE];
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") {
        kernels.insert(0, avx2::KERNEL);
    }
    kernels
}

pub(super) fn best() -> Kernel {
    static BEST: std::sync::OnceLock<Kernel> = std::sync::OnceLock::new();
    *BEST.get_or_init(|| supported()[0])
}

/// Lane masks for every 4-bit membership.
static MASKS: [[u64; 4]; 16] = {
    let mut table = [[0u64; 4]; 16];
    let mut bits = 0;
    while bits < 16 {
        let mut lane = 0;
        while lane < 4 {
            if bits >> lane & 1 == 1 {
                table[bits][lane] = u64::MAX;
            }
            lane += 1;
        }
        bits += 1;
    }
    table
};

/// NEON on AArch64, plain code elsewhere.
struct Baseline;

#[cfg(not(target_arch = "aarch64"))]
impl Members for Baseline {
    #[inline(always)]
    unsafe fn sum(group: &Group, members: u32) -> f64 {
        let (low, high) = (
            &MASKS[(members & 15) as usize],
            &MASKS[(members >> 4) as usize],
        );
        let s: [f64; 4] = std::array::from_fn(|i| {
            f64::from_bits(group[0][i].to_bits() & low[i])
                + f64::from_bits(group[1][i].to_bits() & high[i])
        });
        (s[0] + s[2]) + (s[1] + s[3])
    }
    #[inline(always)]
    unsafe fn add(group: &mut Group, members: u32, value: f64) {
        for (half, members) in group.iter_mut().zip([members & 15, members >> 4]) {
            let mask = &MASKS[members as usize];
            for (out, mask) in half.iter_mut().zip(mask) {
                *out += f64::from_bits(value.to_bits() & mask);
            }
        }
    }
}

#[cfg(target_arch = "aarch64")]
impl Members for Baseline {
    #[inline(always)]
    unsafe fn sum(group: &Group, members: u32) -> f64 {
        use std::arch::aarch64::*;
        // SAFETY: NEON is baseline on AArch64; all loads cover array parts.
        unsafe {
            let part = |half: usize, at: usize, members: u32| {
                let mask = vld1q_u64(MASKS[members as usize].as_ptr().add(at));
                let x = vreinterpretq_u64_f64(vld1q_f64(group[half].as_ptr().add(at)));
                vreinterpretq_f64_u64(vandq_u64(x, mask))
            };
            let (l, h) = (members & 15, members >> 4);
            let first = vaddq_f64(part(0, 0, l), part(1, 0, h));
            let second = vaddq_f64(part(0, 2, l), part(1, 2, h));
            vaddvq_f64(vaddq_f64(first, second))
        }
    }
    #[inline(always)]
    unsafe fn add(group: &mut Group, members: u32, value: f64) {
        use std::arch::aarch64::*;
        // SAFETY: as above; every store covers part of an array.
        unsafe {
            let value = vreinterpretq_u64_f64(vdupq_n_f64(value));
            for (half, members) in group.iter_mut().zip([members & 15, members >> 4]) {
                let mask = &MASKS[members as usize];
                for at in [0, 2] {
                    let out = half.as_mut_ptr().add(at);
                    let part = vandq_u64(value, vld1q_u64(mask.as_ptr().add(at)));
                    vst1q_f64(out, vaddq_f64(vld1q_f64(out), vreinterpretq_f64_u64(part)));
                }
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::{Group, MASKS, Members};
    use std::arch::x86_64::*;

    // SAFETY of every block below: callers enable the instructions, and each
    // load or store covers one array.

    /// `(s0 + s2) + (s1 + s3)`.
    #[inline(always)]
    unsafe fn total(s: __m256d) -> f64 {
        unsafe {
            let pair = _mm_add_pd(_mm256_castpd256_pd128(s), _mm256_extractf128_pd::<1>(s));
            _mm_cvtsd_f64(_mm_add_sd(pair, _mm_unpackhi_pd(pair, pair)))
        }
    }

    pub(super) struct Avx2;
    impl Members for Avx2 {
        #[inline(always)]
        unsafe fn sum(group: &Group, members: u32) -> f64 {
            unsafe {
                let mask = |m: u32| _mm256_loadu_pd(MASKS[m as usize].as_ptr().cast());
                let low = _mm256_and_pd(_mm256_loadu_pd(group[0].as_ptr()), mask(members & 15));
                let high = _mm256_and_pd(_mm256_loadu_pd(group[1].as_ptr()), mask(members >> 4));
                total(_mm256_add_pd(low, high))
            }
        }
        #[inline(always)]
        unsafe fn add(group: &mut Group, members: u32, value: f64) {
            unsafe {
                let value = _mm256_set1_pd(value);
                for (half, members) in group.iter_mut().zip([members & 15, members >> 4]) {
                    let mask = _mm256_loadu_pd(MASKS[members as usize].as_ptr().cast());
                    let out = half.as_mut_ptr();
                    let sum = _mm256_add_pd(_mm256_loadu_pd(out), _mm256_and_pd(value, mask));
                    _mm256_storeu_pd(out, sum);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_variants_return_the_same_bits() {
        let mut state = 3u64;
        let mut next = |n: u32| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 33) % u64::from(n)) as u32
        };
        let groups = 40;
        let x: Vec<Group> = (0..groups)
            .map(|_| std::array::from_fn(|_| std::array::from_fn(|_| f64::from(next(1000)) / 7.0)))
            .collect();
        let patterns: Vec<u32> = (0..300)
            .map(|_| next(groups) << 8 | (1 + next(255)))
            .collect();
        let runs: Vec<(u32, u32)> = (1..=15).map(|length| (length, 1 + next(9))).collect();
        let edges: u32 = runs.iter().map(|&(length, rows)| length * rows).sum();
        let refs: Vec<u16> = (0..edges).map(|_| next(300) as u16).collect();
        let counts: Vec<u32> = (0..runs.iter().map(|r| r.1).sum())
            .map(|_| next(50))
            .collect();
        let run = |kernel: Kernel| {
            let (mut sums, mut scales) = (Vec::new(), vec![9.0; patterns.len()]);
            let rows = Rows {
                runs: &runs,
                refs: &refs,
                counts: &counts,
            };
            // SAFETY: every reference is below 300.
            unsafe { kernel.collect(&patterns, &x, rows, &mut sums, &mut scales) };
            let mut acc = vec![[[0.0; 4]; 2]; groups as usize];
            kernel.scatter(&patterns, &scales, 0, &mut acc);
            let mut x = x.clone();
            let n = groups as usize * 8 - 3;
            let mut alpha = vec![1.0; n];
            let flags = kernel.apply(
                Targets {
                    alpha: &mut alpha,
                    x: &mut x,
                    single: &vec![0.5; n],
                    inverse: &vec![0.001; n],
                },
                &acc,
            );
            let bits = |v: &[f64]| v.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            let x = bits(x.as_flattened().as_flattened());
            (bits(&scales), bits(&alpha), x, flags)
        };
        let expected = run(BASELINE);
        for kernel in supported() {
            assert_eq!(run(kernel), expected);
        }
    }
}
