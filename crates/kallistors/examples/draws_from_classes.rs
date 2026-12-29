//! Bootstrap samples from a class file, handed to other code in memory.
//!
//! Prints the estimated count of each expressed transcript, and the mean and
//! standard deviation of its bootstrap samples:
//!
//! `draws_from_classes FILE INDEX SAMPLES THREADS`

use std::path::Path;

use kallistors::Result;
use kallistors::classes::{ClassFile, Fragments, Reference};
use kallistors::ec::EcList;
use kallistors::quant::{
    BootstrapOptions, EcCountsInput, QuantOptions, QuantResult, bootstrap_counts_grouped,
    em_quantify_grouped,
};

/// Estimate the counts of a sample and call `take` with its bootstrap samples,
/// a few at a time. Each has the estimated counts of all transcripts.
fn estimate(
    file: &ClassFile,
    sample: &str,
    lengths: &[u32],
    samples: usize,
    threads: usize,
    mut take: impl FnMut(Vec<Vec<f64>>),
) -> Result<QuantResult> {
    // The second argument is the dictionary, for files that need one.
    let (info, stored) = file.sample(sample, None)?;
    let input = EcCountsInput {
        ec_list: EcList {
            classes: stored.classes,
        },
        counts: stored.counts,
    };
    let mut options = QuantOptions {
        strand_specific: info.strand,
        ..QuantOptions::default()
    };
    let histogram = match info.fragments {
        Fragments::Observed(histogram) => Some(histogram),
        Fragments::Given { mean, sd } => {
            options.mean_fragment_length = mean;
            options.fragment_length_sd = sd;
            None
        }
    };
    let result = em_quantify_grouped(&input, lengths, histogram.as_deref(), options, threads)?;
    // Parts of 16 use the vector lanes well and need little memory.
    for first in (0..samples).step_by(16) {
        let part = BootstrapOptions {
            first,
            samples: 16.min(samples - first),
            seed: 42,
            ..BootstrapOptions::default()
        };
        take(bootstrap_counts_grouped(
            &input,
            &result.eff_lengths,
            part,
            options,
            threads,
        )?);
    }
    Ok(result)
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [file, index, samples, threads] = args.as_slice() else {
        return Err("usage: draws_from_classes FILE INDEX SAMPLES THREADS".into());
    };
    let file = ClassFile::open(Path::new(file))?;
    // Merged files also have it: `file.reference()`.
    let reference = Reference::from_index(Path::new(index))?;
    file.check_reference(&reference)?;
    let (samples, threads) = (samples.parse()?, threads.parse()?);
    for name in file.sample_names() {
        let mut sums = vec![(0.0, 0.0); reference.names.len()];
        let result = estimate(&file, name, &reference.lengths, samples, threads, |part| {
            for draw in part {
                for ((sum, squares), count) in sums.iter_mut().zip(draw) {
                    *sum += count;
                    *squares += count * count;
                }
            }
        })?;
        let n = samples as f64;
        for ((transcript, count), (sum, squares)) in
            reference.names.iter().zip(&result.est_counts).zip(sums)
        {
            if sum > 0.0 {
                let sd = ((squares - sum * sum / n).max(0.0) / (n - 1.0)).sqrt();
                println!("{name}\t{transcript}\t{count}\t{}\t{sd}", sum / n);
            }
        }
    }
    Ok(())
}
