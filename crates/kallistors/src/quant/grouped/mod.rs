//! The default EM. Not bit-compatible with the classic one.
//!
//! The classic engine stores `count / length` on every edge and adds products
//! in kallisto's order. The count cancels between an EC's denominator and its
//! contributions, so the same update only needs `alpha / length` once per
//! transcript: an edge becomes a bare 32-bit ID, a denominator is a gathered
//! sum and a contribution is one scalar added to every member. The equations
//! are unchanged; the rounding is not.
//!
//! ECs of one gene share long stretches of transcripts. Within a unit of rows
//! every distinct stretch (a pattern: up to eight adjacent transcripts) is
//! summed once per round and rows refer to it, so a round touches far fewer
//! values than the ECs have members.
//!
//! The engine runs exactly the rounds that kallisto's global stopping rule
//! selects. Rounding differences reached 1.5e-8 counts in validation.

use super::*;

mod component;
mod kernel;
mod pack;
mod replicates;
mod team;

use component::{Component, Scratch, build, region_units};
use pack::Unit;
pub use replicates::{BootstrapOptions, BootstrapStart, bootstrap_counts_grouped};

/// Rounds between global checks of the stopping rule.
const TILE: usize = 64;
/// Components with more edges than this run their rows on the whole pool.
const SPLIT_EDGES: usize = 131_072;
/// Row units of a split component. Fixed, so sums do not depend on threads.
const BLOCKS: usize = 64;
/// Pattern groups per region of a split component, updated by one task.
const REGION: usize = 256;
/// A component rests once no transcript moves by more than this (relative) in
/// one round. Relative only, so a tiny but growing transcript never rests.
const REST: f64 = 1e-13;

/// Counts below this are about to underflow and leave the later rounds. A
/// larger cutoff is unsafe: a transcript can fall below 1e-40 and recover.
const NEGLIGIBLE: f64 = 1e-300;

type Lanes = [f64; LANES];
/// The adjacent transcripts one pattern can address.
type Group = [Lanes; 2];
const SPAN: usize = 2 * LANES;
const ZERO: Group = [[0.0; LANES]; 2];

/// Transcripts per vector group.
const LANES: usize = 4;

/// Deal components that are not at rest into bins of similar work, heaviest
/// first.
fn bins(components: &mut [Component], bins: usize) -> Vec<Vec<&mut Component>> {
    let mut out: Vec<Vec<&mut Component>> = (0..bins).map(|_| Vec::new()).collect();
    let mut heap: std::collections::BinaryHeap<_> =
        (0..bins).map(|b| std::cmp::Reverse((0usize, b))).collect();
    for c in components.iter_mut().filter(|c| !c.fixed) {
        let std::cmp::Reverse((load, b)) = heap.pop().expect("at least one bin");
        heap.push(std::cmp::Reverse((load + 64 + c.edges, b)));
        out[b].push(c);
    }
    out
}

/// Whether every class fits a unit's 16-bit references, and all classes and
/// transcripts fit 32-bit numbers.
fn fits(input: &EcCountsInput, transcripts: usize) -> bool {
    let classes = &input.ec_list.classes;
    classes.iter().all(|ec| ec.len() <= 1 << 16)
        && classes.len() < u32::MAX as usize
        && transcripts < 1 << 27
}

fn thread_pool(threads: usize) -> Result<rayon::ThreadPool> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .map_err(|err| Error::InvalidFormat(format!("failed to build EM thread pool: {err}")))
}

/// Quantify with this engine. Sequence bias is not supported. An owned input
/// is released as early as possible.
pub fn em_quantify_grouped(
    input: impl std::borrow::Borrow<EcCountsInput>,
    transcript_lengths: &[u32],
    fragment_length_hist: Option<&[u32]>,
    options: QuantOptions,
    threads: usize,
) -> Result<QuantResult> {
    if options.bias {
        return Err(Error::InvalidFormat(
            "the grouped EM does not support sequence bias".into(),
        ));
    }
    let num_trans = transcript_lengths.len();
    let owner = input;
    let input = owner.borrow();
    check_input(input, num_trans)?;
    // Keep the classic initialization when there are no updates, and fall
    // back for inputs that this engine cannot number.
    if options.max_iter == 0 || !fits(input, num_trans) {
        return em_quantify_with_fragment_histogram_threaded(
            input,
            transcript_lengths,
            None,
            None,
            fragment_length_hist,
            options,
            threads,
        );
    }
    let clock = std::time::Instant::now();
    let eff_lengths = effective_lengths(transcript_lengths, fragment_length_hist, options)?;
    let pool = thread_pool(threads)?;
    let laid_out = clock.elapsed();
    let (mut components, mut est_counts) = pool.install(|| {
        build(
            input,
            &eff_lengths,
            1.0 / num_trans as f64,
            threads > 1,
            false,
        )
    });
    drop(owner);
    // Large components first, so the parallel loop ends evenly.
    components.sort_by_key(|c| std::cmp::Reverse(c.edges));
    let total_edges: usize = components.iter().map(|c| c.edges).sum();
    let largest = components.first().map_or(0, |c| c.edges);
    let prepared = clock.elapsed();
    let split = components.iter().take_while(|c| c.parallel).count();
    let stopped = pool.install(|| run_kallisto(&mut components, split, options));
    let iterated = clock.elapsed();
    // Only convergence prunes tiny abundances. The redistribution that
    // follows still counts against the iteration limit.
    if let Some(rounds) = stopped {
        pool.install(|| {
            components
                .par_iter_mut()
                .for_each_init(Scratch::default, |s, c| {
                    for a in &mut c.alpha {
                        if *a < ALPHA_LIMIT / 10.0 {
                            *a = 0.0;
                        }
                    }
                    if rounds < options.max_iter {
                        c.fixed = false;
                        c.run_tile(1, s);
                    }
                });
        });
    }
    for c in &components {
        for (&t, &a) in c.targets.iter().zip(&c.alpha) {
            est_counts[t as usize] = a;
        }
    }
    if crate::timing::is_enabled() {
        let rounds = stopped.unwrap_or(options.max_iter);
        let updates = components.iter().map(|c| c.updates).max().unwrap_or(0);
        let edge_updates: u64 = components.iter().map(|c| c.edge_updates).sum();
        eprintln!(
            "[grouped-em] components={} split={split} edges={total_edges} largest={largest} rounds={rounds} max_updates={updates} edge_updates={edge_updates} layout={:.4}s build={:.4}s iterate={:.4}s total={:.4}s",
            components.len(),
            laid_out.as_secs_f64(),
            (prepared - laid_out).as_secs_f64(),
            (iterated - prepared).as_secs_f64(),
            clock.elapsed().as_secs_f64(),
        );
    }
    let tpm = counts_to_tpm(&est_counts, &eff_lengths);
    Ok(QuantResult {
        est_counts,
        tpm,
        eff_lengths,
        post_bias: None,
    })
}

/// Run the rounds kallisto runs: stop at the first round past the minimum in
/// which no component changes. A tile that overshoots is repeated from its
/// saved start for exactly the needed rounds. Returns the stopping round,
/// or `None` if the limit was reached without convergence.
fn run_kallisto(
    components: &mut Vec<Component>,
    mut split: usize,
    options: QuantOptions,
) -> Option<usize> {
    let mut done = 0;
    let mut scratch = Scratch::default();
    while done < options.max_iter {
        let rounds = TILE.min(options.max_iter - done);
        // A tile inside the mandatory rounds can never be the last one.
        let can_stop = done + rounds > options.min_rounds.saturating_add(1);
        let saved: Vec<(Vec<f64>, bool)> = if can_stop {
            components
                .par_iter()
                .map(|c| (c.alpha.clone(), c.fixed))
                .collect()
        } else {
            Vec::new()
        };
        let mut tile = |components: &mut [Component], split: usize, rounds: usize| {
            let (large, small) = components.split_at_mut(split);
            small.iter_mut().for_each(|c| c.changed = 0);
            for c in large {
                c.run_tile(rounds, &mut scratch);
            }
            bins(small, 4 * rayon::current_num_threads())
                .into_par_iter()
                .with_max_len(1)
                .for_each_init(Scratch::default, |s, bin| {
                    for c in bin {
                        c.run_tile(rounds, s);
                    }
                });
        };
        tile(components, split, rounds);
        let changed = components.iter().fold(0u64, |bits, c| bits | c.changed);
        let stop = (0..rounds)
            .find(|&round| done + round > options.min_rounds && changed >> round & 1 == 0);
        if let Some(round) = stop {
            if round + 1 < rounds {
                for (c, (alpha, fixed)) in components.iter_mut().zip(saved) {
                    c.alpha = alpha;
                    c.fixed = fixed;
                }
                tile(components, split, round + 1);
            }
            return Some(done + round + 1);
        }
        done += rounds;
        if done == options.max_iter {
            break;
        }
        let threads = rayon::current_num_threads();
        *components = std::mem::take(components)
            .into_par_iter()
            .flat_map_iter(|mut c| match c.prune(NEGLIGIBLE) {
                Some(rows) => c.disconnect(&rows, threads > 1),
                None => vec![c],
            })
            .collect();
        components.sort_by_key(|c| std::cmp::Reverse(c.edges));
        split = components.iter().take_while(|c| c.parallel).count();
    }
    None
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// Numbers below the one asked for.
    pub(super) fn random(seed: u64) -> impl FnMut(u32) -> u32 {
        let mut state = seed;
        move |n| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 33) % u64::from(n)) as u32
        }
    }

    /// Overlapping gene-like classes, one component large enough to split.
    pub(super) fn input(genes: u32, per_gene: u32, rows: usize) -> (EcCountsInput, Vec<u32>) {
        let mut next = random(7);
        let targets = genes * per_gene;
        let mut classes = std::collections::BTreeSet::new();
        while classes.len() < rows {
            let gene = next(genes) * per_gene;
            let mut ec: Vec<u32> = (0..1 + next(per_gene))
                .map(|_| gene + next(per_gene))
                .collect();
            if next(20) == 0 {
                ec.push(next(targets));
            }
            ec.sort_unstable();
            ec.dedup();
            classes.insert(ec);
        }
        let classes: Vec<_> = classes.into_iter().collect();
        let counts = classes.iter().map(|_| next(200)).collect();
        let lengths = (0..targets).map(|_| 300 + next(4000)).collect();
        (
            EcCountsInput {
                ec_list: EcList { classes },
                counts,
            },
            lengths,
        )
    }

    #[test]
    fn same_rounds_and_counts_as_the_classic_engine() {
        for (genes, per_gene, rows) in [(40, 7, 400), (900, 60, 14_000)] {
            let options = QuantOptions::default();
            let (counts, lengths) = input(genes, per_gene, rows);
            let exact = em_quantify(&counts, &lengths, None, None, options).unwrap();
            for threads in [1, 4] {
                {
                    let (counts, _) = input(genes, per_gene, rows);
                    let got =
                        em_quantify_grouped(counts, &lengths, None, options, threads).unwrap();
                    assert_eq!(got.eff_lengths, exact.eff_lengths);
                    for (a, b) in got.est_counts.iter().zip(&exact.est_counts) {
                        assert!((a - b).abs() <= 1e-6, "{a} {b}");
                    }
                }
            }
        }
    }

    #[test]
    fn iteration_limit_includes_the_final_update() {
        // At equal lengths, the first round gives 20 and 10. The next
        // redistributes the shared count in a different proportion.
        let input = || EcCountsInput {
            ec_list: EcList {
                classes: vec![vec![0], vec![0, 1], vec![2]],
            },
            counts: vec![10, 20, 7],
        };
        let lengths = [900; 4];
        for (min_rounds, max_iter) in [
            (50, 0),
            (50, 1),
            (50, 2),
            (50, 51),
            (50, 52),
            (50, 53),
            // Convergence on the last round prunes; exhaustion alone does not.
            (51, 53),
            (100, 53),
            (100, 64),
            (100, 65),
            (usize::MAX, 2),
        ] {
            let options = QuantOptions {
                min_rounds,
                max_iter,
                ..QuantOptions::default()
            };
            let expected = em_quantify(&input(), &lengths, None, None, options).unwrap();
            for threads in [1, 4] {
                let got = em_quantify_grouped(input(), &lengths, None, options, threads).unwrap();
                for (a, b) in got.est_counts.iter().zip(&expected.est_counts) {
                    assert!(
                        (a - b).abs() < 1e-12,
                        "min={min_rounds} max={max_iter} threads={threads}: {a} vs {b}"
                    );
                }
            }
        }
    }

    #[test]
    fn unusual_inputs_are_handled() {
        let run = |classes: Vec<Vec<u32>>, counts: Vec<u32>| {
            em_quantify_grouped(
                EcCountsInput {
                    ec_list: EcList { classes },
                    counts,
                },
                &[500, 600, 700],
                None,
                QuantOptions::default(),
                2,
            )
        };
        assert_eq!(run(vec![], vec![]).unwrap().est_counts, [0.0; 3]);
        assert_eq!(
            run(vec![vec![1]], vec![9]).unwrap().est_counts,
            [0.0, 9.0, 0.0]
        );
        assert_eq!(run(vec![vec![0, 1]], vec![0]).unwrap().est_counts, [0.0; 3]);
        let shared: f64 = run(vec![vec![0, 1], vec![2]], vec![10, 5])
            .unwrap()
            .est_counts
            .iter()
            .sum();
        assert!((shared - 15.0).abs() < 1e-9);
        assert!(run(vec![vec![0]], vec![]).is_err());
    }
}
