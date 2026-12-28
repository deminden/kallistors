//! Bootstrap samples against a plain EM.

use super::*;

/// One sample by the textbook: every component on its own, dense sums.
fn plain(
    input: &EcCountsInput,
    lengths: &[f64],
    start: impl Fn(u32) -> f64,
    options: QuantOptions,
) -> Vec<f64> {
    let mut group: Vec<usize> = (0..lengths.len()).collect();
    for _ in 0..lengths.len() {
        for ec in &input.ec_list.classes {
            let least = ec.iter().map(|&t| group[t as usize]).min().unwrap();
            ec.iter().for_each(|&t| group[t as usize] = least);
        }
    }
    let mut result = vec![0.0; lengths.len()];
    for first in 0..lengths.len() {
        let members: Vec<u32> = (0..lengths.len() as u32)
            .filter(|&t| group[t as usize] == first)
            .collect();
        let rows: Vec<(&[u32], f64)> = input
            .ec_list
            .classes
            .iter()
            .zip(&input.counts)
            .filter(|(ec, _)| group[ec[0] as usize] == first)
            .map(|(ec, &count)| (ec.as_slice(), f64::from(count)))
            .collect();
        let mut alpha: Vec<f64> = (0..lengths.len() as u32).map(&start).collect();
        let update = |alpha: &mut Vec<f64>| {
            let mut new = vec![0.0; lengths.len()];
            for &(ec, count) in &rows {
                let share = |t: u32| alpha[t as usize] / lengths[t as usize];
                let sum: f64 = ec.iter().map(|&t| share(t)).sum();
                if sum > 0.0 {
                    ec.iter()
                        .for_each(|&t| new[t as usize] += count * share(t) / sum);
                }
            }
            let changed = members.iter().any(|&t| {
                let (old, new) = (alpha[t as usize], new[t as usize]);
                new > ALPHA_CHANGE_LIMIT && (new - old).abs() > ALPHA_CHANGE * new
            });
            *alpha = new;
            changed
        };
        let mut rounds = 0;
        while rounds < options.max_iter {
            let changed = update(&mut alpha);
            rounds += 1;
            if !changed && rounds > options.min_rounds + 1 {
                for a in &mut alpha {
                    *a = if *a < ALPHA_LIMIT / 10.0 { 0.0 } else { *a };
                }
                if rounds < options.max_iter {
                    update(&mut alpha);
                }
                break;
            }
        }
        members
            .iter()
            .for_each(|&t| result[t as usize] = alpha[t as usize]);
    }
    result
}

/// The resampled input behind a sample's counts.
fn resampled(input: &EcCountsInput, layouts: &Layouts, counts: &[u32]) -> EcCountsInput {
    let mut sample = vec![0; input.counts.len()];
    for (&id, &count) in layouts.classes.iter().zip(counts) {
        sample[id as usize] = count;
    }
    EcCountsInput {
        ec_list: EcList {
            classes: input.ec_list.classes.clone(),
        },
        counts: sample,
    }
}

#[test]
fn samples_equal_a_plain_em_at_any_width_and_thread_count() {
    let (input, lengths) = super::super::tests::input(12, 6, 90);
    let lengths: Vec<f64> = lengths.iter().map(|&l| f64::from(l)).collect();
    for start in [BootstrapStart::Random, BootstrapStart::Uniform] {
        for max_iter in [1, 2, 51, 52, 53, 10_000] {
            let options = QuantOptions {
                max_iter,
                ..QuantOptions::default()
            };
            for samples in [1, 2, 3, 5, 13] {
                let bootstrap = BootstrapOptions {
                    samples,
                    seed: 7,
                    start,
                };
                let one =
                    bootstrap_counts_grouped(&input, &lengths, bootstrap, options, 1).unwrap();
                let four =
                    bootstrap_counts_grouped(&input, &lengths, bootstrap, options, 4).unwrap();
                assert_eq!(one, four);
                let layouts = Layouts::new(&input, &lengths);
                let plan = Plan::new(&layouts, bootstrap, options);
                for (k, got) in one.iter().enumerate() {
                    let sample = resampled(&input, &layouts, &plan.counts[k]);
                    let expected = plain(&sample, &lengths, |t| plan.start(k, t), options);
                    for (t, (a, b)) in got.iter().zip(&expected).enumerate() {
                        assert!(
                            (a - b).abs() < 1e-4 * (1.0 + b),
                            "{start:?} max={max_iter} {k}/{samples} transcript {t}: {a} {b}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_split_component_gives_the_samples_of_the_same_model_on_any_team() {
    let (input, lengths) = super::super::tests::input(900, 60, 14_000);
    let lengths: Vec<f64> = lengths.iter().map(|&l| f64::from(l)).collect();
    let run = |samples, threads| {
        let bootstrap = BootstrapOptions {
            samples,
            seed: 3,
            ..Default::default()
        };
        bootstrap_counts_grouped(
            &input,
            &lengths,
            bootstrap,
            QuantOptions::default(),
            threads,
        )
        .unwrap()
    };
    assert!(Layouts::new(&input, &lengths).items[0].component.parallel);
    let nine = run(9, 1);
    assert_eq!(nine, run(9, 4));
    // Which rows settle depends on the samples that run together. That
    // can move the last round, which matters for few transcripts.
    let three = run(3, 2);
    let pairs = || nine.iter().flatten().zip(three.iter().flatten());
    let differ = pairs().filter(|&(a, b)| (a - b).abs() > 1e-3 * (1.0 + b));
    let differ = differ.count() * 1000 / pairs().count();
    assert!(differ < 10, "{differ} of 1000 values");
    let reads: u32 = input.counts.iter().sum();
    for sample in &nine {
        let total: f64 = sample.iter().sum();
        assert!((total - f64::from(reads)).abs() < 1e-6, "{total} {reads}");
    }
}

#[test]
fn random_starts_show_what_the_reads_cannot_tell_apart() {
    // Two transcripts share all their reads; a third has its own.
    let input = EcCountsInput {
        ec_list: EcList {
            classes: vec![vec![0, 1], vec![2], vec![2, 3]],
        },
        counts: vec![1000, 1000, 0],
    };
    let spread = |start| {
        let bootstrap = BootstrapOptions {
            samples: 40,
            seed: 1,
            start,
        };
        let samples =
            bootstrap_counts_grouped(&input, &[500.0; 4], bootstrap, QuantOptions::default(), 2)
                .unwrap();
        let deviation = |t: usize| {
            let mean = samples.iter().map(|s| s[t]).sum::<f64>() / 40.0;
            (samples.iter().map(|s| (s[t] - mean).powi(2)).sum::<f64>() / 39.0).sqrt()
        };
        assert!(samples.iter().all(|s| s[3] == 0.0));
        (deviation(0), deviation(2))
    };
    let (uniform, own) = spread(BootstrapStart::Uniform);
    let (random, same) = spread(BootstrapStart::Random);
    // Half the reads, with half of their sampling error, or any share.
    assert!(uniform < 20.0, "{uniform}");
    assert!(random > 200.0, "{random}");
    assert_eq!(own, same);
}

#[test]
fn unusual_bootstraps_are_handled() {
    let run = |classes: Vec<Vec<u32>>, counts: Vec<u32>, samples, max_iter| {
        let input = EcCountsInput {
            ec_list: EcList { classes },
            counts,
        };
        let bootstrap = BootstrapOptions {
            samples,
            ..Default::default()
        };
        let options = QuantOptions {
            max_iter,
            ..QuantOptions::default()
        };
        bootstrap_counts_grouped(&input, &[500.0, 600.0, 700.0], bootstrap, options, 2)
    };
    assert!(run(vec![vec![0]], vec![3], 0, 100).unwrap().is_empty());
    assert_eq!(run(vec![], vec![], 2, 100).unwrap(), vec![[0.0; 3]; 2]);
    assert_eq!(run(vec![vec![0, 1]], vec![0], 1, 100).unwrap(), [[0.0; 3]]);
    assert_eq!(
        run(vec![vec![1]], vec![9], 1, 100).unwrap(),
        [[0.0, 9.0, 0.0]]
    );
    // As the other engines: no update leaves the starting point.
    let start = 1.0 / 3.0;
    assert_eq!(run(vec![vec![0, 1]], vec![5], 1, 0).unwrap(), [[start; 3]]);
    assert!(run(vec![vec![0]], vec![], 1, 100).is_err());
}

#[test]
fn a_class_too_large_for_a_unit_is_handled() {
    let all: Vec<u32> = (0..70_000).collect();
    let input = EcCountsInput {
        ec_list: EcList {
            classes: vec![all, vec![5]],
        },
        counts: vec![30, 12],
    };
    let bootstrap = BootstrapOptions {
        samples: 2,
        ..Default::default()
    };
    let lengths = vec![500.0; 70_000];
    let samples =
        bootstrap_counts_grouped(&input, &lengths, bootstrap, QuantOptions::default(), 2).unwrap();
    for sample in samples {
        assert!((sample.iter().sum::<f64>() - 42.0).abs() < 1e-6);
    }
}

#[test]
fn samples_do_not_depend_on_the_order_of_the_classes() {
    let (input, lengths) = super::super::tests::input(12, 6, 90);
    let lengths: Vec<f64> = lengths.iter().map(|&l| f64::from(l)).collect();
    let reversed = EcCountsInput {
        ec_list: EcList {
            classes: input.ec_list.classes.iter().rev().cloned().collect(),
        },
        counts: input.counts.iter().rev().copied().collect(),
    };
    let run = |input| {
        let bootstrap = BootstrapOptions {
            samples: 3,
            ..Default::default()
        };
        bootstrap_counts_grouped(input, &lengths, bootstrap, QuantOptions::default(), 2).unwrap()
    };
    assert_eq!(run(&input), run(&reversed));
}
