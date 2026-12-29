mod args;
mod batch;
mod estimate;
mod output;
mod stored;

use anyhow::{Context, Result, anyhow};
pub use args::QuantArgs;
use kallistors::classes::StrandCounts;
use kallistors::pseudoalign::{
    BifrostIndex, EcCounts, FragmentFilter, MatchCacheAllocation, PseudoalignOptions, Strand,
    StrandSpecific,
};
use std::borrow::Cow;
use std::path::Path;
use std::time::Instant;

type Reads = kallistors::io::FastqReader<kallistors::io::FastqInput>;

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

/// How fragment lengths of read pairs were sampled.
#[derive(Clone, Copy)]
struct Sampling {
    samples: usize,
    threads: usize,
}

struct MappedSample {
    name: String,
    counts: EcCounts,
    /// The strand filter of `counts`.
    strand: Option<StrandSpecific>,
    /// Counts of the same classes for all filters, if they are kept.
    strands: Option<StrandCounts>,
    /// Mean and standard deviation for single reads.
    given_fragments: Option<(f64, f64)>,
    sampling: Option<Sampling>,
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
        fragment_length_threads: args.fragment_length_threads.map(|n| n as usize),
        match_cache_size,
        reuse_repeated_reads: !classic,
        investigation: super::investigation_options_from_env(),
        ..args.mapping.options()
    };

    let cache_allocation = match_cache_size.allocation(args.threads)?;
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
    if !args.from_classes.is_empty() {
        return run.run_stored();
    }
    let start_time = format_start_time();
    let inputs = if let Some(manifest) = &args.batch {
        Inputs::Batch(batch::read_manifest(manifest, args.single)?)
    } else {
        let (first, second) = resolve_reads(&args)?;
        Inputs::Sample(first, second)
    };
    eprintln!(
        "[quant] match cache: {} ({} bytes per worker; {} bytes total across {} workers)",
        args.match_cache_size,
        cache_allocation.bytes_per_worker(),
        cache_allocation.total_bytes(),
        cache_allocation.workers()
    );

    run.mark_phase("index_begin");
    // Strands of the index are only loaded with a filter.
    let load_options = PseudoalignOptions {
        strand_specific: strand_specific.or(args.all_strands.then_some(StrandSpecific::FR)),
        ..options
    };
    let index_path = args.index.as_deref().context("quant needs an index")?;
    let mut index = super::build_quant_index(
        index_path,
        load_positional_info,
        args.threads,
        load_options,
        !classic,
        filter.map(|filter| filter.fragment_length),
    )
    .map_err(|err| anyhow!("pseudoalign failed: {err}"))?;
    if !classic {
        super::suggest_tables("quant", index_path, &index);
    }
    index.prepare_read_mapping(load_options, args.threads.max(1));
    run.mark_phase("index_end");

    match inputs {
        Inputs::Batch(samples) => run.run_batch(index, samples),
        Inputs::Sample(first, second) => {
            let mapped = run.map_sample(&index, run.sample_name(), first, second, start_time)?;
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
                    sample.id.clone(),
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
        name: String,
        reads1: &Path,
        reads2: Option<&Path>,
        start_time: String,
    ) -> Result<MappedSample> {
        let args = self.args;
        let start = Instant::now();
        self.mark_phase("reads_begin");
        let (counts, strands) = if args.all_strands {
            let (counts, strands) = self.map_all_strands(index, reads1, reads2)?;
            (counts, Some(strands))
        } else {
            (self.map_reads(index, reads1, reads2, self.options)?, None)
        };
        self.mark_phase("reads_end");
        let single = reads2.is_none();
        Ok(MappedSample {
            name,
            counts,
            strand: self.options.strand_specific,
            strands,
            given_fragments: single.then_some((self.fragment_length, self.fragment_length_sd)),
            sampling: (!single).then(|| Sampling {
                samples: args.fragment_length_samples,
                threads: self
                    .options
                    .fragment_length_threads
                    .unwrap_or(args.threads.max(1)),
            }),
            start_time,
            start,
        })
    }

    /// Name of a sample that has no other: the output directory's.
    fn sample_name(&self) -> String {
        let directory = || self.args.out_dir.file_name()?.to_str().map(str::to_owned);
        let name = self.args.sample_name.clone().or_else(directory);
        name.unwrap_or_else(|| "sample".into())
    }

    fn open_reads(&self, path: &Path, files: usize) -> kallistors::Result<Reads> {
        // The mapping threads need about half as many threads that decode their
        // reads, over all files. The classic engine has its own rule. A single
        // thread does everything itself.
        let threads = self.args.threads.max(1);
        let decoders = match threads {
            1 => Some(0),
            _ if self.classic => None,
            _ => Some((threads / 2 / files).max(2)),
        };
        kallistors::io::open_fastq_reader_with(path, decoders)
    }

    fn map_reads(
        &self,
        index: &BifrostIndex,
        reads1: &Path,
        reads2: Option<&Path>,
        options: PseudoalignOptions,
    ) -> Result<EcCounts> {
        let threads = self.args.threads.max(1);
        let files = 1 + usize::from(reads2.is_some());
        let mut reader1 = self.open_reads(reads1, files)?;
        let mut reader2 = reads2
            .map(|path| self.open_reads(path, files))
            .transpose()?;
        if let Some(reader2) = reader2.as_mut() {
            kallistors::pseudoalign::pseudoalign_paired_bifrost_with_options_threaded(
                index,
                &mut reader1,
                reader2,
                Strand::Unstranded,
                options,
                threads,
            )
        } else {
            kallistors::pseudoalign::pseudoalign_single_end_bifrost_with_options_threaded(
                index,
                &mut reader1,
                Strand::Unstranded,
                self.filter,
                options,
                threads,
            )
        }
        .map_err(|err| anyhow!("pseudoalign failed: {err}"))
    }

    /// Counts with the sample's own strand filter, and with all of them.
    fn map_all_strands(
        &self,
        index: &BifrostIndex,
        reads1: &Path,
        reads2: Option<&Path>,
    ) -> Result<(EcCounts, StrandCounts)> {
        if let Some(reads2) = reads2 {
            let (mut counts, sides) =
                kallistors::pseudoalign::pseudoalign_paired_bifrost_oriented_threaded(
                    index,
                    &mut self.open_reads(reads1, 2)?,
                    &mut self.open_reads(reads2, 2)?,
                    self.options,
                    self.args.threads.max(1),
                )
                .map_err(|err| anyhow!("pseudoalign failed: {err}"))?;
            let strands = stored::all_strands(&mut counts, sides);
            return Ok((counts, strands));
        }
        if reads1 == Path::new("-") {
            return Err(anyhow!(
                "--all-strands maps single reads three times and needs a file"
            ));
        }
        // One pass cannot apply the filter for fragment lengths as well.
        let filters = [None, Some(StrandSpecific::FR), Some(StrandSpecific::RF)];
        let map = |strand_specific| {
            let options = PseudoalignOptions {
                strand_specific,
                ..self.options
            };
            self.map_reads(index, reads1, None, options)
        };
        let mapped = filters.into_iter().map(map).collect::<Result<Vec<_>>>()?;
        let own = filters
            .iter()
            .position(|&f| f == self.options.strand_specific);
        Ok(stored::combine_strands(
            mapped,
            own.expect("one of all filters"),
        ))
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
