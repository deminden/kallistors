//! Estimation and output of a mapped sample.

use std::borrow::Cow;
use std::fs;
use std::path::Path;

use anyhow::{Result, anyhow};
use kallistors::pseudoalign::EcCounts;
use kallistors::quant::{
    BootstrapLayout, FragmentLengths, QuantResult, RunSettings, SampledFragments,
    write_abundance_h5_with,
};

use super::{MappedSample, QuantReference, QuantRun};

impl QuantRun<'_> {
    #[allow(clippy::too_many_arguments)]
    fn h5_output<'a>(
        &'a self,
        target_names: &'a [&'a str],
        reference: &QuantReference<'a>,
        result: &'a kallistors::quant::QuantResult,
        bootstrap_est_counts: &'a [&'a [f64]],
        reads_processed: u64,
        fragment_length_hist: Option<&'a [u32]>,
        bias_observed: Option<&'a [u32]>,
        start_time: &'a str,
    ) -> kallistors::quant::H5QuantOutput<'a> {
        kallistors::quant::H5QuantOutput {
            target_names,
            target_lengths: reference.lengths,
            result,
            bootstrap_est_counts,
            reads_processed,
            fragment_length_hist,
            bias_observed,
            index_version: reference.index_version,
            kallisto_version: concat!("kallistors ", env!("CARGO_PKG_VERSION")),
            call: &self.call,
            start_time,
        }
    }

    pub(super) fn quantify_and_write<'names>(
        &self,
        mapped: MappedSample,
        out_dir: &Path,
        reference: &QuantReference<'_>,
        load_names: impl FnOnce() -> kallistors::Result<Cow<'names, [String]>> + Send,
    ) -> Result<()> {
        let args = self.args;
        // Class files refer to the names of the transcripts.
        let mut load_names = Some(load_names);
        let mut names = None;
        if args.save_classes || args.classes_only {
            let loaded = load_names.take().expect("names are loaded once")()?;
            self.save_classes(&mapped, &loaded, reference, out_dir)?;
            names = Some(loaded);
        }
        if args.classes_only {
            self.mark_phase("output_end");
            println!(
                "{}, time: {:.2?}",
                summary(&mapped.counts),
                mapped.start.elapsed()
            );
            self.print_timings();
            return Ok(());
        }
        let MappedSample {
            counts: ec_counts,
            strand,
            given_fragments,
            sampling,
            start_time,
            start,
            ..
        } = mapped;
        let single = given_fragments.is_some();
        let (mean_fragment_length, fragment_length_sd) = given_fragments
            .or_else(|| estimate_paired_fragment_lengths(&ec_counts))
            .unwrap_or((200.0, 20.0));
        if !single && let Some(stats) = ec_counts.fragment_length_stats.as_ref() {
            eprintln!(
                "[quant] fragment length estimate: {} observations, mean {:.3}, sd {:.3}",
                stats.count(),
                mean_fragment_length,
                fragment_length_sd
            );
        }
        let summary = summary(&ec_counts);
        let unique = kallistors::pseudoalign::unique_pseudoaligned_reads(&ec_counts);
        let kallistors::pseudoalign::EcCounts {
            ec_list,
            counts,
            reads_processed,
            reads_aligned,
            bias,
            fragment_length_stats: _,
            fragment_length_hist,
        } = ec_counts;
        let ec_input = kallistors::quant::EcCountsInput {
            ec_list: kallistors::ec::EcList { classes: ec_list },
            counts,
        };

        let quant_options = kallistors::quant::QuantOptions {
            mean_fragment_length,
            fragment_length_sd,
            bias: args.bias,
            strand_specific: strand,
            ..kallistors::quant::QuantOptions::default()
        };
        // Single reads have no observed fragments and follow the given lengths.
        let observed_lengths = fragment_length_hist.as_deref().filter(|_| !single);
        let mut ec_input = Some(ec_input);
        self.mark_phase("em_begin");
        let matrix = args.bootstrap_matrix && args.bootstrap_samples > 0;
        // Only the output needs the names, and all of the HDF5 file but the
        // counts is known: a spare thread prepares both meanwhile.
        let in_parts = args.threads > 1 && !args.plaintext && !matrix;
        let prepare = || -> kallistors::Result<_> {
            let names = match (names, load_names) {
                (Some(names), _) => names,
                (None, load) => load.expect("names are loaded once")()?,
            };
            let file = if in_parts && !args.classic && !args.bias {
                let targets = names.iter().map(String::as_str).collect::<Vec<_>>();
                let pending = QuantResult {
                    est_counts: vec![0.0; targets.len()],
                    tpm: Vec::new(),
                    eff_lengths: kallistors::quant::effective_lengths(
                        reference.lengths,
                        observed_lengths,
                        quant_options,
                    )?,
                    post_bias: None,
                };
                let samples = vec![pending.est_counts.as_slice(); args.bootstrap_samples];
                kallistors::quant::PreparedH5::new(self.h5_output(
                    &targets,
                    reference,
                    &pending,
                    &samples,
                    reads_processed,
                    fragment_length_hist.as_deref(),
                    None,
                    &start_time,
                ))?
            } else {
                None
            };
            Ok((names, file))
        };
        let mut quantify = || {
            self.estimate(
                &mut ec_input,
                reference,
                bias.as_ref(),
                observed_lengths,
                quant_options,
            )
        };
        let (transcript_names, prepared_h5, result) = if args.threads > 1 {
            std::thread::scope(|scope| -> Result<_> {
                let prepared = scope.spawn(prepare);
                let result = quantify()?;
                self.mark_phase("em_end");
                let (names, prepared_h5) = prepared
                    .join()
                    .map_err(|_| anyhow!("name reader panicked"))??;
                Ok((names, prepared_h5, result))
            })?
        } else {
            let result = quantify()?;
            self.mark_phase("em_end");
            let (names, prepared_h5) = prepare()?;
            (names, prepared_h5, result)
        };
        let output_timing = kallistors::timing::scoped(kallistors::timing::Stage::QuantOutput);
        fs::create_dir_all(out_dir)?;
        let abundance_path = out_dir.join("abundance.tsv");
        let run_info_path = out_dir.join("run_info.json");
        let target_names = transcript_names
            .iter()
            .map(String::as_str)
            .collect::<Vec<_>>();
        let write_tsv = || {
            kallistors::quant::write_abundance_tsv_from_parts_threaded(
                &abundance_path,
                &target_names,
                reference.lengths,
                &result,
                if args.plaintext || args.bootstrap_samples > 0 {
                    args.threads
                } else {
                    args.threads.saturating_sub(1).max(1)
                },
            )
        };

        let write_other_outputs = || -> Result<()> {
            let bootstrap_counts = match &ec_input {
                Some(input) => self.bootstraps(input, &result.eff_lengths, quant_options)?,
                None => Vec::new(),
            };
            if args.plaintext {
                self.write_bootstrap_tsvs(
                    &bootstrap_counts,
                    out_dir,
                    &target_names,
                    reference,
                    &result.eff_lengths,
                )?;
            }

            if let Some(file) = prepared_h5 {
                // Without bootstraps, the TSV is written at the same time.
                let threads = if bootstrap_counts.is_empty() {
                    1
                } else {
                    args.threads
                };
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()?;
                let path = out_dir.join("abundance.h5");
                pool.install(|| file.write(&path, &result.est_counts, &bootstrap_counts))?;
            } else if !args.plaintext {
                let h5_path = out_dir.join("abundance.h5");
                let bootstrap_counts = bootstrap_counts
                    .iter()
                    .map(Vec::as_slice)
                    .collect::<Vec<_>>();
                let layout = if matrix {
                    BootstrapLayout::Matrix
                } else {
                    BootstrapLayout::Vectors
                };
                write_abundance_h5_with(
                    &h5_path,
                    layout,
                    self.h5_output(
                        &target_names,
                        reference,
                        &result,
                        &bootstrap_counts,
                        reads_processed,
                        fragment_length_hist.as_deref(),
                        bias.as_ref().map(|counts| counts.counts.as_slice()),
                        &start_time,
                    ),
                )?;
            }

            Ok(())
        };
        // Reserve one requested worker for HDF5 while TSV uses the remaining budget.
        // Bootstraps use the full pool, so their path finishes TSV first.
        if args.threads > 1 && !args.plaintext && args.bootstrap_samples == 0 {
            std::thread::scope(|scope| -> Result<()> {
                let tsv = scope.spawn(write_tsv);
                let other = write_other_outputs();
                tsv.join()
                    .map_err(|_| anyhow!("abundance TSV writer panicked"))??;
                other
            })?;
        } else {
            write_tsv()?;
            write_other_outputs()?;
        }

        let p_pseudoaligned = percent(reads_aligned, reads_processed);
        let p_unique = percent(unique, reads_processed);
        let run_info = kallistors::quant::RunInfo {
            n_targets: transcript_names.len(),
            n_bootstraps: args.bootstrap_samples,
            n_processed: reads_processed,
            n_pseudoaligned: reads_aligned,
            n_unique: unique,
            p_pseudoaligned,
            p_unique,
            kallisto_version: format!("kallistors {}", env!("CARGO_PKG_VERSION")),
            index_version: reference.index_version,
            kmer_length: reference.k as u32,
            start_time,
            call: self.call.clone(),
        };
        let settings = RunSettings {
            match_cache: args
                .from_classes
                .is_empty()
                .then_some(self.cache_allocation),
            fragment_lengths: Some(FragmentLengths {
                mean: mean_fragment_length,
                sd: fragment_length_sd,
                sampled: sampling.map(|sampling| SampledFragments {
                    fragments: fragment_length_hist
                        .iter()
                        .flatten()
                        .map(|&n| u64::from(n))
                        .sum(),
                    requested: sampling.samples,
                    threads: sampling.threads,
                }),
            }),
        };
        run_info.write_json_with_settings(&run_info_path, &settings)?;
        drop(output_timing);
        self.mark_phase("output_end");

        println!("{summary}, time: {:.2?}", start.elapsed());
        self.print_timings();
        Ok(())
    }
}

fn summary(counts: &EcCounts) -> String {
    format!(
        "processed: {}, aligned: {}, ecs: {}",
        counts.reads_processed,
        counts.reads_aligned,
        counts.ec_list.len()
    )
}

fn percent(numer: u64, denom: u64) -> f64 {
    if denom == 0 {
        0.0
    } else {
        numer as f64 * 100.0 / denom as f64
    }
}

fn estimate_paired_fragment_lengths(ec_counts: &EcCounts) -> Option<(f64, f64)> {
    let stats = ec_counts.fragment_length_stats.as_ref()?;
    let mean = stats.mean()?;
    let sd = stats.sd().unwrap_or(0.0);
    Some((mean, sd))
}
