//! The loops of one round, over the samples in the lanes of vectors.
//!
//! They are compiled for each instruction set they gain from, and one is
//! chosen when the program runs. All variants add in the same order and return
//! the same bits.

use super::*;

/// Bootstrap samples differ by far more than single precision loses.
pub(super) type Real = f32;
pub(super) type Lanes<const K: usize> = [Real; K];

/// All bits or none for each lane.
pub(super) type Mask<const K: usize> = [u32; K];

pub(super) fn any<const K: usize>(mask: &Mask<K>) -> bool {
    let mut all = 0;
    for &lane in mask {
        all |= lane;
    }
    all != 0
}

/// Put values back in some lanes.
pub(super) fn keep<const K: usize>(x: &mut [Lanes<K>], before: &[Lanes<K>], lanes: [bool; K]) {
    for (x, before) in x.iter_mut().zip(before) {
        for k in 0..K {
            x[k] = if lanes[k] { before[k] } else { x[k] };
        }
    }
}

/// Abundances over length below this become zero before they are subnormal.
const VANISHED: Real = 1e-30;

/// Reads of a row over its denominator, or zero without any mass.
#[inline(always)]
pub(super) fn share(count: u32, sum: Real) -> Real {
    let share = count as Real / sum;
    if sum > 0.0 { share } else { 0.0 }
}

/// Instructions that this processor has beyond the ones always used.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Level {
    Baseline,
    #[cfg(target_arch = "x86_64")]
    Avx2,
    #[cfg(target_arch = "x86_64")]
    Avx512,
}

impl Level {
    /// All that this processor has, best first.
    fn supported() -> Vec<Self> {
        #[allow(unused_mut)]
        let mut levels = vec![Self::Baseline];
        #[cfg(target_arch = "x86_64")]
        if is_x86_feature_detected!("avx2") {
            levels.insert(0, Self::Avx2);
            if is_x86_feature_detected!("avx512f") && is_x86_feature_detected!("avx512vl") {
                levels.insert(0, Self::Avx512);
            }
        }
        levels
    }

    #[inline]
    fn best() -> Self {
        static BEST: std::sync::OnceLock<Level> = std::sync::OnceLock::new();
        *BEST.get_or_init(|| Self::supported()[0])
    }
}

/// Define `$name`, which runs `$plain` compiled for the instructions of a
/// level.
macro_rules! variants {
    ($name:ident, $plain:ident, ($($argument:ident: $type:ty),*) $(-> $result:ty)?) => {
        /// # Safety
        /// The processor has the instructions of `level`, and what the loop
        /// asks for.
        #[inline(always)]
        unsafe fn $name<const K: usize>(level: Level, $($argument: $type),*) $(-> $result)? {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2")]
                unsafe fn avx2<const K: usize>($($argument: $type),*) $(-> $result)? {
                    // SAFETY: the caller's promise.
                    #[allow(unused_unsafe)]
                    unsafe { $plain($($argument),*) }
                }
                #[target_feature(enable = "avx2,avx512f,avx512vl")]
                unsafe fn avx512<const K: usize>($($argument: $type),*) $(-> $result)? {
                    // SAFETY: as above.
                    #[allow(unused_unsafe)]
                    unsafe { $plain($($argument),*) }
                }
                match level {
                    // SAFETY: as above.
                    Level::Avx2 => return unsafe { avx2($($argument),*) },
                    Level::Avx512 => return unsafe { avx512($($argument),*) },
                    Level::Baseline => {}
                }
            }
            let _ = level;
            // SAFETY: as above.
            #[allow(unused_unsafe)]
            unsafe { $plain($($argument),*) }
        }
    };
}

variants!(gather_at, gather_loop, (patterns: &[u32], x: &[Lanes<K>], sums: &mut Vec<Lanes<K>>));
variants!(collect_at, collect_loop, (
    unit: &Unit,
    x: &[Lanes<K>],
    counts: &[[u32; K]],
    sums: &mut Vec<Lanes<K>>,
    scales: &mut [Lanes<K>]
));
variants!(scatter_at, scatter_loop, (
    patterns: &[u32],
    scales: &[Lanes<K>],
    first: usize,
    acc: &mut [Lanes<K>]
));
variants!(apply_at, apply_loop, (
    x: &mut [Lanes<K>],
    acc: &[Lanes<K>],
    single: &[Lanes<K>],
    inverse: &[f64]
) -> [bool; K]);

variants!(apply_groups_at, apply_groups_loop, (
    groups: &[(u16, Mask<K>)],
    x: &mut [Lanes<K>],
    acc: [&[Lanes<K>]; 2],
    single: &[Lanes<K>],
    inverse: &[f64]
) -> [bool; K]);

/// Sum the members of every pattern.
#[inline(always)]
pub(super) fn gather<const K: usize>(patterns: &[u32], x: &[Lanes<K>], sums: &mut Vec<Lanes<K>>) {
    // SAFETY: `best` is supported.
    unsafe { gather_at(Level::best(), patterns, x, sums) }
}

/// Collect every row's `count / denominator` in its patterns' scales.
///
/// # Safety
/// Every reference must be below the number of patterns.
#[inline(always)]
pub(super) unsafe fn collect<const K: usize>(
    unit: &Unit,
    x: &[Lanes<K>],
    counts: &[[u32; K]],
    sums: &mut Vec<Lanes<K>>,
    scales: &mut [Lanes<K>],
) {
    // SAFETY: `best` is supported; the rest is the caller's promise.
    unsafe { collect_at(Level::best(), unit, x, counts, sums, scales) }
}

/// Add each pattern's scale to its members; `first` is the group at `acc[0]`.
#[inline(always)]
pub(super) fn scatter<const K: usize>(
    patterns: &[u32],
    scales: &[Lanes<K>],
    first: usize,
    acc: &mut [Lanes<K>],
) {
    // SAFETY: `best` is supported.
    unsafe { scatter_at(Level::best(), patterns, scales, first, acc) }
}

/// Finish the round for some transcripts. Returns the lanes that changed by
/// kallisto's measure.
#[inline(always)]
pub(super) fn apply<const K: usize>(
    x: &mut [Lanes<K>],
    acc: &[Lanes<K>],
    single: &[Lanes<K>],
    inverse: &[f64],
) -> [bool; K] {
    // SAFETY: `best` is supported.
    unsafe { apply_at(Level::best(), x, acc, single, inverse) }
}

/// As `apply`, for some groups of transcripts and the given lanes of each.
/// `acc` is in two parts.
#[inline(always)]
pub(super) fn apply_groups<const K: usize>(
    groups: &[(u16, Mask<K>)],
    x: &mut [Lanes<K>],
    acc: [&[Lanes<K>]; 2],
    single: &[Lanes<K>],
    inverse: &[f64],
) -> [bool; K] {
    // SAFETY: `best` is supported.
    unsafe { apply_groups_at(Level::best(), groups, x, acc, single, inverse) }
}

#[inline(always)]
fn gather_loop<const K: usize>(patterns: &[u32], x: &[Lanes<K>], sums: &mut Vec<Lanes<K>>) {
    // Not from an iterator, whose loop would be compiled on its own.
    sums.resize(patterns.len(), [0.0; K]);
    for (sum, &p) in sums.iter_mut().zip(patterns) {
        let group = &x[(p >> 8) as usize * SPAN..];
        let mut members = p & 255;
        let mut total = [0.0; K];
        while members != 0 {
            let x = &group[members.trailing_zeros() as usize];
            for k in 0..K {
                total[k] += x[k];
            }
            members &= members - 1;
        }
        *sum = total;
    }
}

/// # Safety
/// Every reference must be below the number of patterns.
#[inline(always)]
unsafe fn collect_loop<const K: usize>(
    unit: &Unit,
    x: &[Lanes<K>],
    counts: &[[u32; K]],
    sums: &mut Vec<Lanes<K>>,
    scales: &mut [Lanes<K>],
) {
    scales.fill([0.0; K]);
    gather_loop(&unit.patterns, x, sums);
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
            let scale: Lanes<K> = std::array::from_fn(|k| share(count[k], sum[k]));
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

#[inline(always)]
fn scatter_loop<const K: usize>(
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

/// The new value of a transcript in one lane, and whether it changed.
#[inline(always)]
fn update(x: Real, acc: Real, single: Real, inverse: Real) -> (Real, bool) {
    let new = (single + x * acc) * inverse;
    let limit = ALPHA_CHANGE_LIMIT as Real * inverse;
    let changed = (new > limit) & ((new - x).abs() > ALPHA_CHANGE as Real * new);
    (if new < VANISHED { 0.0 } else { new }, changed)
}

#[inline(always)]
fn apply_loop<const K: usize>(
    x: &mut [Lanes<K>],
    acc: &[Lanes<K>],
    single: &[Lanes<K>],
    inverse: &[f64],
) -> [bool; K] {
    let mut all = [0u32; K];
    for (((x, acc), single), &inverse) in x.iter_mut().zip(acc).zip(single).zip(inverse) {
        for k in 0..K {
            let (new, changed) = update(x[k], acc[k], single[k], inverse as Real);
            all[k] |= u32::from(changed);
            x[k] = new;
        }
    }
    all.map(|c| c != 0)
}

#[inline(always)]
fn apply_groups_loop<const K: usize>(
    groups: &[(u16, Mask<K>)],
    x: &mut [Lanes<K>],
    acc: [&[Lanes<K>]; 2],
    single: &[Lanes<K>],
    inverse: &[f64],
) -> [bool; K] {
    let mut all = [0u32; K];
    for (group, lanes) in groups {
        let part = usize::from(*group) * SPAN..;
        let acc = acc.map(|acc| acc[part.clone()].iter());
        let [first, second] = acc;
        let transcripts = x[part.clone()].iter_mut().zip(first.zip(second));
        let fixed = single[part.clone()].iter().zip(&inverse[part]);
        for ((x, (first, second)), (single, &inverse)) in transcripts.zip(fixed).take(SPAN) {
            for k in 0..K {
                let acc = first[k] + second[k];
                let (new, changed) = update(x[k], acc, single[k], inverse as Real);
                let (new, old) = (new.to_bits(), x[k].to_bits());
                x[k] = Real::from_bits((new & lanes[k]) | (old & !lanes[k]));
                all[k] |= u32::from(changed) & lanes[k];
            }
        }
    }
    all.map(|c| c != 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_variants_return_the_same_bits() {
        const K: usize = 16;
        let mut next = crate::quant::grouped::tests::random(3);
        let groups = 40;
        let n = groups as usize * SPAN;
        let mut lanes = |n: usize| -> Vec<Lanes<K>> {
            (0..n)
                .map(|_| std::array::from_fn(|_| next(1000) as Real / 7.0))
                .collect()
        };
        let (x, single) = (lanes(n), lanes(n));
        let runs: Vec<(u32, u32)> = (1..=15).map(|length| (length, 1 + next(9))).collect();
        let rows: u32 = runs.iter().map(|r| r.1).sum();
        let unit = Unit {
            patterns: (0..300)
                .map(|_| next(groups) << 8 | (1 + next(255)))
                .collect(),
            refs: (0..runs.iter().map(|&(length, rows)| length * rows).sum())
                .map(|_| next(300) as u16)
                .collect(),
            runs,
            ..Unit::default()
        };
        let counts: Vec<[u32; K]> = (0..rows)
            .map(|_| std::array::from_fn(|_| next(50)))
            .collect();
        let groups: Vec<(u16, Mask<K>)> = (0..groups as u16)
            .step_by(3)
            .map(|g| (g, std::array::from_fn(|_| next(2).wrapping_neg())))
            .collect();
        let run = |level: Level| {
            let mut x = x.clone();
            let mut scales = vec![[9.0; K]; 300];
            let mut acc = vec![[0.0; K]; n];
            // SAFETY: the instructions are supported; references are below 300.
            let changed = unsafe {
                collect_at(level, &unit, &x, &counts, &mut Vec::new(), &mut scales);
                scatter_at(level, &unit.patterns, &scales, 0, &mut acc);
                let changed = apply_at(level, &mut x, &acc, &single, &vec![0.001; n]);
                (
                    changed,
                    apply_groups_at(
                        level,
                        &groups,
                        &mut x,
                        [&acc, &single],
                        &single,
                        &vec![0.002; n],
                    ),
                )
            };
            let bits =
                |v: &[Lanes<K>]| -> Vec<u32> { v.iter().flatten().map(|v| v.to_bits()).collect() };
            (bits(&scales), bits(&x), changed)
        };
        let expected = run(Level::Baseline);
        for level in Level::supported() {
            assert_eq!(run(level), expected, "{level:?}");
        }
    }
}
