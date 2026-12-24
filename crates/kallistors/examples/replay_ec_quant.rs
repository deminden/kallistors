//! Diagnostic EM replay with fixed EC counts and a saved fragment histogram.
//! Inputs: EC TSV (contiguous IDs), one length per line, one histogram bin per
//! line, output TSV, threads, max iterations or `default`, optional min rounds.
//! No reads or index needed.

use kallistors::quant::{
    QuantOptions, em_quantify_with_fragment_histogram_threaded, load_ec_counts,
};
use std::{env, fs, io::Write, path::Path};

fn integers(path: &str) -> anyhow::Result<Vec<u32>> {
    fs::read_to_string(path)?
        .lines()
        .map(|line| Ok(line.parse()?))
        .collect()
}

fn main() -> anyhow::Result<()> {
    let args: Vec<_> = env::args().collect();
    anyhow::ensure!(
        args.len() == 7 || args.len() == 8,
        "Usage: replay_ec_quant EC.tsv LENGTHS HISTOGRAM OUTPUT.tsv THREADS MAX_ITER_OR_DEFAULT [MIN_ROUNDS]"
    );
    kallistors::timing::set_enabled(env::var_os("KALLISTORS_TIMINGS").is_some());
    let input = load_ec_counts(Path::new(&args[1]))?;
    let lengths = integers(&args[2])?;
    let mut options = QuantOptions::default();
    // `mean:MEAN:SD` replays the single-end Gaussian fragment model.
    let histogram = if let Some(model) = args[3].strip_prefix("mean:") {
        let (mean, sd) = model.split_once(':').unwrap_or((model, "20"));
        options.mean_fragment_length = mean.parse()?;
        options.fragment_length_sd = sd.parse()?;
        None
    } else {
        Some(integers(&args[3])?)
    };
    if args[6] != "default" {
        options.max_iter = args[6].parse()?;
    }
    if args.len() == 8 {
        options.min_rounds = args[7].parse()?;
    }
    // GROUPED_EM=1 selects the default engine of `quant`, otherwise the classic one runs.
    let started = std::time::Instant::now();
    let result = if env::var_os("GROUPED_EM").is_some() {
        kallistors::quant::em_quantify_grouped(
            input,
            &lengths,
            histogram.as_deref(),
            options,
            args[5].parse()?,
        )?
    } else {
        em_quantify_with_fragment_histogram_threaded(
            &input,
            &lengths,
            None,
            None,
            histogram.as_deref(),
            options,
            args[5].parse()?,
        )?
    };
    eprintln!("[replay] em_seconds={:.4}", started.elapsed().as_secs_f64());
    let mut file = std::io::BufWriter::new(fs::File::create(&args[4])?);
    writeln!(file, "target_id\teff_length\test_counts\ttpm")?;
    for (i, ((eff, count), tpm)) in result
        .eff_lengths
        .iter()
        .zip(&result.est_counts)
        .zip(&result.tpm)
        .enumerate()
    {
        writeln!(file, "{i}\t{eff:.17}\t{count:.17}\t{tpm:.17}")?;
    }
    Ok(())
}
