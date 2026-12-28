mod batch;

use anyhow::{Context, Result, anyhow};
use kallistors::pseudoalign::{
    BifrostIndex, EcCounts, FragmentFilter, MatchCacheAllocation, PseudoalignOptions, Strand,
};
use std::borrow::Cow;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Debug, clap::Args)]
#[group(skip)]
pub struct QuantArgs {
    #[arg(short = 'i', long)]
    index: PathBuf,
    #[arg(short = 'o', long = "output-dir", alias = "out")]
    out_dir: PathBuf,
    #[arg(short = 't', long, default_value_t = 1)]
    threads: usize,
    /// Aggregate match-cache budget across workers; auto scales with threads.
    #[arg(long, default_value = "auto", value_name = "SIZE")]
    pub(crate) match_cache_size: kallistors::pseudoalign::MatchCacheSize,
    /// Map and quantify exactly as versions before 0.8. The default engine is
    /// faster; its estimated counts can differ in the last digits.
    #[arg(long)]
    classic: bool,
    #[arg(long)]
    timings: bool,
    #[arg(long)]
    single: bool,
    #[arg(short = 'l', long = "fragment-length")]
    fragment_length: Option<f64>,
    /// Qualifying paired fragments used to estimate length; 0 uses all.
    #[arg(long, default_value_t = 10_000)]
    fragment_length_samples: usize,
    #[arg(short = 's', long = "fragment-length-sd")]
    fragment_length_sd: Option<f64>,
    #[arg(long)]
    single_overhang: bool,
    #[arg(long)]
    fr_stranded: bool,
    #[arg(long)]
    rf_stranded: bool,
    #[arg(long)]
    bias: bool,
    #[arg(long)]
    transcripts: Option<PathBuf>,
    #[arg(short = 'b', long = "bootstrap-samples", default_value_t = 0)]
    bootstrap_samples: usize,
    #[arg(long, default_value_t = 42)]
    seed: u64,
    #[arg(long)]
    plaintext: bool,
    #[command(flatten)]
    mapping: super::MappingArgs,
    #[arg(
        long,
        hide = true,
        help = "Unsupported by quant; use bus for BAM output"
    )]
    pseudobam: bool,
    #[arg(
        long,
        hide = true,
        help = "Unsupported by quant; use bus for BAM output"
    )]
    genomebam: bool,
    /// Quantify samples from a TSV manifest using one prepared index.
    #[arg(long, conflicts_with = "reads", value_name = "MANIFEST")]
    batch: Option<PathBuf>,
    #[arg(required_unless_present = "batch", num_args = 1..=2)]
    reads: Vec<PathBuf>,
}

enum Inputs<'a> {
    Sample(&'a Path, Option<&'a Path>),
    Batch(Vec<batch::BatchSample>),
}

struct QuantRun<'a> {
    args: &'a QuantArgs,
    /// Whether the classic engine runs.
    classic: bool,
    options: PseudoalignOptions,
    filter: Option<FragmentFilter>,
    fragment_length: f64,
    fragment_length_sd: f64,
    cache_allocation: MatchCacheAllocation,
    timings: bool,
    call: String,
}

struct MappedSample {
    counts: EcCounts,
    start_time: String,
    start: Instant,
}

struct QuantReference<'a> {
    lengths: &'a [u32],
    sequences: Option<&'a [Vec<u8>]>,
    index_version: u64,
    k: usize,
}

pub fn run(args: QuantArgs) -> Result<()> {
    let strand_specific = super::strand_specific(args.fr_stranded, args.rf_stranded)?;
    if args.bias && args.transcripts.is_none() {
        return Err(anyhow!("--bias requires --transcripts"));
    }
    if args.pseudobam {
        return Err(anyhow!("--pseudobam is not supported yet"));
    }
    if args.genomebam {
        return Err(anyhow!("--genomebam is not supported yet"));
    }
    if args.single_overhang && !args.single {
        return Err(anyhow!("--single-overhang requires --single"));
    }

    let timings = args.timings || std::env::var_os("KALLISTORS_TIMINGS").is_some();
    kallistors::timing::set_enabled(timings);
    kallistors::timing::reset();

    let start_time = format_start_time();
    let inputs = if let Some(manifest) = &args.batch {
        Inputs::Batch(batch::read_manifest(manifest, args.single)?)
    } else {
        let (first, second) = resolve_reads(&args)?;
        Inputs::Sample(first, second)
    };
    let single = args.single;
    let fragment_length = if single {
        args.fragment_length
            .ok_or_else(|| anyhow!("--single requires -l/--fragment-length"))?
    } else if args.fragment_length.is_some() {
        return Err(anyhow!("-l/--fragment-length is only valid with --single"));
    } else {
        0.0
    };
    let fragment_length_sd = if single {
        args.fragment_length_sd
            .ok_or_else(|| anyhow!("--single requires -s/--fragment-length-sd"))?
    } else if args.fragment_length_sd.is_some() {
        return Err(anyhow!(
            "-s/--fragment-length-sd is only valid with --single"
        ));
    } else {
        0.0
    };

    let filter = if single && fragment_length > 0.0 {
        Some(FragmentFilter {
            fragment_length: fragment_length as u32,
            single_overhang: args.single_overhang,
        })
    } else {
        None
    };
    let load_positional_info = filter
        .map(|v| !v.single_overhang && v.fragment_length > 0)
        .unwrap_or(false);
    if args.bias && !args.classic {
        eprintln!("[quant] --bias uses the classic engine");
    }
    let classic = args.classic || args.bias;
    let match_cache_size = if classic {
        args.match_cache_size
    } else {
        args.match_cache_size
            .with_repeated_reads_reused(args.threads)
    };
    let options = PseudoalignOptions {
        strand_specific,
        bias: args.bias,
        fragment_length_samples: args.fragment_length_samples,
        match_cache_size,
        reuse_repeated_reads: !classic,
        investigation: super::investigation_options_from_env(),
        ..args.mapping.options()
    };

    let cache_allocation = match_cache_size.allocation(args.threads)?;
    eprintln!(
        "[quant] match cache: {} ({} bytes per worker; {} bytes total across {} workers)",
        args.match_cache_size,
        cache_allocation.bytes_per_worker(),
        cache_allocation.total_bytes(),
        cache_allocation.workers()
    );

    let run = QuantRun {
        args: &args,
        classic,
        options,
        filter,
        fragment_length,
        fragment_length_sd,
        cache_allocation,
        timings,
        call: std::env::args().collect::<Vec<_>>().join(" "),
    };
    run.mark_phase("index_begin");
    let mut index = super::build_quant_index(
        &args.index,
        load_positional_info,
        args.threads,
        options,
        !classic,
        filter.map(|filter| filter.fragment_length),
    )
    .map_err(|err| anyhow!("pseudoalign failed: {err}"))?;
    if !classic {
        super::suggest_tables("quant", &args.index, &index);
    }
    index.prepare_read_mapping(options, args.threads.max(1));
    run.mark_phase("index_end");

    match inputs {
        Inputs::Batch(samples) => run.run_batch(index, samples),
        Inputs::Sample(first, second) => {
            let mapped = run.map_sample(&index, first, second, start_time)?;
            // Release the graph before allocating transcript sequences and EM/output arrays.
            let names = index.take_transcript_names();
            let lengths = std::mem::take(&mut index.transcript_lengths);
            let (index_version, k) = (index.index_version, index.k);
            // The EM and output do not need the graph: release it beside them.
            let retired = if args.threads > 1 {
                Some(std::thread::spawn(move || index.retire()))
            } else {
                index.retire();
                None
            };
            let sequences = run.load_sequences(names.eager_slice())?;
            let reference = QuantReference {
                lengths: &lengths,
                sequences: sequences.as_deref(),
                index_version,
                k,
            };
            let result = run.quantify_and_write(mapped, &args.out_dir, &reference, move || {
                names.load().map(Cow::Owned)
            });
            if let Some(retired) = retired {
                retired
                    .join()
                    .map_err(|_| anyhow!("index release panicked"))?;
            }
            result
        }
    }
}

impl QuantRun<'_> {
    fn run_batch(&self, mut index: BifrostIndex, samples: Vec<batch::BatchSample>) -> Result<()> {
        self.print_timings();
        let names = index.take_transcript_names().load()?;
        let sequences = self.load_sequences(&names)?;
        let reference = QuantReference {
            lengths: &index.transcript_lengths,
            sequences: sequences.as_deref(),
            index_version: index.index_version,
            k: index.k,
        };
        for sample in samples {
            eprintln!("[quant] sample {}", sample.id);
            kallistors::timing::reset();
            let out_dir = self.args.out_dir.join(&sample.id);
            let result = self
                .map_sample(
                    &index,
                    &sample.reads1,
                    sample.reads2.as_deref(),
                    format_start_time(),
                )
                .and_then(|mapped| {
                    self.quantify_and_write(mapped, &out_dir, &reference, || {
                        Ok(Cow::Borrowed(names.as_slice()))
                    })
                });
            result.with_context(|| format!("quant batch sample {:?}", sample.id))?;
        }
        index.retire();
        Ok(())
    }

    fn load_sequences(&self, names: &[String]) -> Result<Option<Vec<Vec<u8>>>> {
        if self.args.bias {
            let fasta = self
                .args
                .transcripts
                .as_deref()
                .expect("validated bias FASTA");
            Ok(Some(kallistors::quant::load_transcript_sequences(
                fasta, names,
            )?))
        } else {
            Ok(None)
        }
    }

    // The benchmark harness timestamps these flushed stderr markers externally.
    fn mark_phase(&self, phase: &str) {
        if self.timings {
            eprintln!("[quant-stage] {phase}");
        }
    }

    fn print_timings(&self) {
        if self.timings {
            eprintln!("[timings]");
            for timing in kallistors::timing::snapshot() {
                eprintln!(
                    "{}\t{:.3}s",
                    timing.stage.label(),
                    timing.duration.as_secs_f64()
                );
            }
        }
    }

    fn map_sample(
        &self,
        index: &BifrostIndex,
        reads1: &Path,
        reads2: Option<&Path>,
        start_time: String,
    ) -> Result<MappedSample> {
        let threads = self.args.threads.max(1);
        // The mapping threads need about half as many threads that decode their
        // reads, over all files. The classic engine has its own rule. A single
        // thread does everything itself.
        let files = 1 + usize::from(reads2.is_some());
        let decoders = match threads {
            1 => Some(0),
            _ if self.classic => None,
            _ => Some((threads / 2 / files).max(2)),
        };
        let open = |path: &Path| kallistors::io::open_fastq_reader_with(path, decoders);
        let mut reader1 = open(reads1)?;
        let mut reader2 = reads2.map(open).transpose()?;

        let start = Instant::now();
        self.mark_phase("reads_begin");
        let ec_counts = if let Some(reader2) = reader2.as_mut() {
            kallistors::pseudoalign::pseudoalign_paired_bifrost_with_options_threaded(
                index,
                &mut reader1,
                reader2,
                Strand::Unstranded,
                self.options,
                threads,
            )
        } else {
            kallistors::pseudoalign::pseudoalign_single_end_bifrost_with_options_threaded(
                index,
                &mut reader1,
                Strand::Unstranded,
                self.filter,
                self.options,
                threads,
            )
        }
        .map_err(|err| anyhow!("pseudoalign failed: {err}"))?;

        self.mark_phase("reads_end");
        Ok(MappedSample {
            counts: ec_counts,
            start_time,
            start,
        })
    }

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

    fn quantify_and_write<'names>(
        &self,
        mapped: MappedSample,
        out_dir: &Path,
        reference: &QuantReference<'_>,
        load_names: impl FnOnce() -> kallistors::Result<Cow<'names, [String]>> + Send,
    ) -> Result<()> {
        let args = self.args;
        let single = args.single;
        let MappedSample {
            counts: ec_counts,
            start_time,
            start,
        } = mapped;
        let (mean_fragment_length, fragment_length_sd) = if single {
            (self.fragment_length, self.fragment_length_sd)
        } else {
            estimate_paired_fragment_lengths(&ec_counts).unwrap_or((200.0, 20.0))
        };
        if !single && let Some(stats) = ec_counts.fragment_length_stats.as_ref() {
            eprintln!(
                "[quant] fragment length estimate: {} observations, mean {:.3}, sd {:.3}",
                stats.count(),
                mean_fragment_length,
                fragment_length_sd
            );
        }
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
        let ec_class_count = ec_list.len();
        let ec_input = kallistors::quant::EcCountsInput {
            ec_list: kallistors::ec::EcList { classes: ec_list },
            counts,
        };

        let quant_options = kallistors::quant::QuantOptions {
            mean_fragment_length,
            fragment_length_sd,
            bias: args.bias,
            strand_specific: self.options.strand_specific,
            ..kallistors::quant::QuantOptions::default()
        };
        // Single reads have no observed fragments and follow the given lengths.
        let observed_lengths = fragment_length_hist.as_deref().filter(|_| !single);
        let mut ec_input = Some(ec_input);
        self.mark_phase("em_begin");
        // Only the output needs the names, and all of the HDF5 file but the
        // counts is known: a spare thread prepares both meanwhile.
        let prepare = || -> kallistors::Result<_> {
            let names = load_names()?;
            let file = if !args.classic && args.threads > 1 && !args.plaintext && !args.bias {
                let targets = names.iter().map(String::as_str).collect::<Vec<_>>();
                let pending = kallistors::quant::QuantResult {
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
        let mut quantify = || -> kallistors::Result<_> {
            let _em_timing = kallistors::timing::scoped(kallistors::timing::Stage::Em);
            // Bootstraps need the classes again.
            if args.bootstrap_samples > 0 && !self.classic {
                return kallistors::quant::em_quantify_grouped(
                    ec_input.as_ref().expect("bootstrap EC input retained"),
                    reference.lengths,
                    observed_lengths,
                    quant_options,
                    args.threads,
                );
            }
            if args.bootstrap_samples > 0 {
                return kallistors::quant::em_quantify_with_fragment_histogram_threaded(
                    ec_input.as_ref().expect("bootstrap EC input retained"),
                    reference.lengths,
                    reference.sequences,
                    bias.as_ref(),
                    observed_lengths,
                    quant_options,
                    args.threads,
                );
            }
            let ec_input = ec_input.take().expect("owned EC input available");
            if self.classic {
                kallistors::quant::em_quantify_owned_with_fragment_histogram_threaded(
                    ec_input,
                    reference.lengths,
                    reference.sequences,
                    bias.as_ref(),
                    observed_lengths,
                    quant_options,
                    args.threads,
                )
            } else {
                kallistors::quant::em_quantify_grouped(
                    ec_input,
                    reference.lengths,
                    observed_lengths,
                    quant_options,
                    args.threads,
                )
            }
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
            let bootstrap_timing = kallistors::timing::scoped(kallistors::timing::Stage::Bootstrap);
            let bootstrap_counts = if args.bootstrap_samples == 0 {
                Vec::new()
            } else if args.classic {
                kallistors::quant::bootstrap_quantify_threaded(
                    ec_input.as_ref().expect("bootstrap EC input retained"),
                    &result.eff_lengths,
                    args.bootstrap_samples,
                    args.seed,
                    quant_options,
                    args.threads,
                )?
                .into_iter()
                .map(|sample| sample.est_counts)
                .collect()
            } else {
                kallistors::quant::bootstrap_counts_grouped(
                    ec_input.as_ref().expect("bootstrap EC input retained"),
                    &result.eff_lengths,
                    kallistors::quant::BootstrapOptions {
                        samples: args.bootstrap_samples,
                        seed: args.seed,
                        ..Default::default()
                    },
                    quant_options,
                    args.threads,
                )?
            };
            drop(bootstrap_timing);

            if args.bootstrap_samples > 0 && args.plaintext {
                for (idx, counts) in bootstrap_counts.iter().enumerate() {
                    let path = out_dir.join(format!("bs_abundance_{idx}.tsv"));
                    kallistors::quant::write_abundance_tsv_from_parts_threaded(
                        &path,
                        &target_names,
                        reference.lengths,
                        &kallistors::quant::QuantResult::from_counts(
                            counts.clone(),
                            &result.eff_lengths,
                        ),
                        args.threads,
                    )?;
                }
            }

            if let Some(file) = prepared_h5 {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(if args.bootstrap_samples > 0 {
                        args.threads
                    } else {
                        1
                    })
                    .build()?;
                pool.install(|| {
                    let path = out_dir.join("abundance.h5");
                    file.write(&path, &result.est_counts, &bootstrap_counts)
                })?;
            } else if !args.plaintext {
                let h5_path = out_dir.join("abundance.h5");
                let bootstrap_counts = bootstrap_counts
                    .iter()
                    .map(Vec::as_slice)
                    .collect::<Vec<_>>();
                kallistors::quant::write_abundance_h5(
                    &h5_path,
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
        run_info.write_json_with_match_cache(&run_info_path, self.cache_allocation)?;
        drop(output_timing);
        self.mark_phase("output_end");

        println!(
            "processed: {}, aligned: {}, ecs: {}, time: {:.2?}",
            reads_processed,
            reads_aligned,
            ec_class_count,
            start.elapsed()
        );
        self.print_timings();
        Ok(())
    }
}

fn resolve_reads(args: &QuantArgs) -> Result<(&Path, Option<&Path>)> {
    if args.single && args.reads.len() != 1 {
        return Err(anyhow!("--single expects exactly one reads file"));
    }
    if !args.single && args.reads.len() != 2 {
        return Err(anyhow!("paired-end quant expects two reads files"));
    }
    let reads1 = args.reads.first().ok_or_else(|| anyhow!("missing reads"))?;
    let reads2 = args.reads.get(1).map(|p| p.as_path());
    Ok((reads1.as_path(), reads2))
}

fn percent(numer: u64, denom: u64) -> f64 {
    if denom == 0 {
        0.0
    } else {
        numer as f64 * 100.0 / denom as f64
    }
}

fn estimate_paired_fragment_lengths(
    ec_counts: &kallistors::pseudoalign::EcCounts,
) -> Option<(f64, f64)> {
    let stats = ec_counts.fragment_length_stats.as_ref()?;
    let mean = stats.mean()?;
    let sd = stats.sd().unwrap_or(0.0);
    Some((mean, sd))
}

fn format_start_time() -> String {
    let format = time::format_description::parse_borrowed::<1>(
        "[weekday repr:short] [month repr:short] [day padding:space] [hour]:[minute]:[second] [year]",
    )
    .unwrap_or_else(|_| Vec::new());
    match time::OffsetDateTime::now_local() {
        Ok(dt) => dt.format(&format).unwrap_or_else(|_| dt.to_string()),
        Err(_) => {
            let dt = time::OffsetDateTime::now_utc();
            dt.format(&format).unwrap_or_else(|_| dt.to_string())
        }
    }
}
