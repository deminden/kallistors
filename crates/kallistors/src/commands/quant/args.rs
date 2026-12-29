//! Options of `quant`.

use std::path::PathBuf;

#[derive(Debug, clap::Args)]
#[group(skip)]
#[command(group(clap::ArgGroup::new("class_output").multiple(true)))]
pub struct QuantArgs {
    /// Not needed with --from-classes if a file or the dictionary has the
    /// names of the transcripts.
    #[arg(short = 'i', long, required_unless_present = "from_classes")]
    pub(crate) index: Option<PathBuf>,
    /// Directory for the results.
    #[arg(short = 'o', long = "output-dir", alias = "out")]
    pub(crate) out_dir: PathBuf,
    /// Threads for mapping, estimates and output.
    #[arg(short = 't', long, default_value_t = 1)]
    pub(crate) threads: usize,
    /// Aggregate match-cache budget across workers; auto scales with threads.
    #[arg(long, default_value = "auto", value_name = "SIZE")]
    pub(crate) match_cache_size: kallistors::pseudoalign::MatchCacheSize,
    /// Map and quantify exactly as versions before 0.8. The default engine is
    /// faster; its estimated counts can differ in the last digits.
    #[arg(long)]
    pub(crate) classic: bool,
    /// Print how long each stage takes.
    #[arg(long)]
    pub(crate) timings: bool,
    /// Single-end reads; needs -l and -s.
    #[arg(long)]
    pub(crate) single: bool,
    /// Mean fragment length of single-end reads.
    #[arg(short = 'l', long = "fragment-length")]
    pub(crate) fragment_length: Option<f64>,
    /// Qualifying paired fragments used to estimate length; 0 uses all.
    #[arg(long, default_value_t = 10_000)]
    pub(crate) fragment_length_samples: usize,
    /// Sample fragment lengths as a run with this many threads does, however
    /// many are used [default: the number of threads].
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    pub(crate) fragment_length_threads: Option<u32>,
    /// Standard deviation of the fragment lengths of single-end reads.
    #[arg(short = 's', long = "fragment-length-sd")]
    pub(crate) fragment_length_sd: Option<f64>,
    /// Also count single-end reads whose fragment would reach past the end of a
    /// transcript.
    #[arg(long)]
    pub(crate) single_overhang: bool,
    /// Only count fragments whose first read is in the direction of the
    /// transcript.
    #[arg(long)]
    pub(crate) fr_stranded: bool,
    /// Only count fragments whose first read is in the opposite direction, as
    /// from most dUTP kits.
    #[arg(long)]
    pub(crate) rf_stranded: bool,
    /// Correct for sequence bias; needs --transcripts.
    #[arg(long)]
    pub(crate) bias: bool,
    /// FASTA file of the transcripts in the index, for --bias.
    #[arg(long)]
    pub(crate) transcripts: Option<PathBuf>,
    /// Number of bootstrap samples.
    #[arg(short = 'b', long = "bootstrap-samples", default_value_t = 0)]
    pub(crate) bootstrap_samples: usize,
    /// Seed of the bootstrap samples.
    #[arg(long, default_value_t = 42)]
    pub(crate) seed: u64,
    /// Write bootstrap samples as one matrix of single precision, for expressed
    /// transcripts only. It is smaller, but only programs that know it read it.
    #[arg(long, conflicts_with = "plaintext")]
    pub(crate) bootstrap_matrix: bool,
    /// Write bootstrap samples as text files, and no HDF5 file.
    #[arg(long)]
    pub(crate) plaintext: bool,
    /// Also write the class counts, from which the sample can be quantified
    /// again without its reads, to classes.kec in the output directory.
    #[arg(long, group = "class_output", conflicts_with = "from_classes")]
    pub(crate) save_classes: bool,
    /// Only write classes.kec: map the reads, but do not quantify them.
    #[arg(long, group = "class_output", conflicts_with_all = ["from_classes", "bias", "bootstrap_samples", "bootstrap_matrix", "plaintext"])]
    pub(crate) classes_only: bool,
    /// Keep the counts for both strands and without a strand filter.
    #[arg(long, requires = "class_output", conflicts_with = "bias")]
    pub(crate) all_strands: bool,
    /// Dictionary that class files refer to, from `kallistors classes`.
    #[arg(long, value_name = "FILE")]
    pub(crate) class_dictionary: Option<PathBuf>,
    /// Name of the sample in its class file [default: the output directory's].
    #[arg(long, requires = "class_output", conflicts_with = "batch")]
    pub(crate) sample_name: Option<String>,
    /// Quantify samples of class files instead of reads. Takes files,
    /// directories to search for *.kec, and @lists of files.
    #[arg(long, value_name = "FILE", num_args = 1.., conflicts_with_all = ["reads", "batch", "bias", "single"])]
    pub(crate) from_classes: Vec<PathBuf>,
    /// Only quantify these samples; separate names with commas.
    #[arg(long, requires = "from_classes", value_delimiter = ',')]
    pub(crate) samples: Vec<String>,
    /// Use the counts without a strand filter from files with --all-strands.
    #[arg(long, requires = "from_classes", conflicts_with_all = ["fr_stranded", "rf_stranded"])]
    pub(crate) unstranded: bool,
    #[command(flatten)]
    pub(in crate::commands) mapping: crate::commands::MappingArgs,
    #[arg(
        long,
        hide = true,
        help = "Unsupported by quant; use bus for BAM output"
    )]
    pub(crate) pseudobam: bool,
    #[arg(
        long,
        hide = true,
        help = "Unsupported by quant; use bus for BAM output"
    )]
    pub(crate) genomebam: bool,
    /// Quantify samples from a TSV manifest using one prepared index.
    #[arg(long, conflicts_with = "reads", value_name = "MANIFEST")]
    pub(crate) batch: Option<PathBuf>,
    /// One FASTQ file with --single, otherwise two. Can be gzip-compressed.
    #[arg(required_unless_present_any = ["batch", "from_classes"], num_args = 1..=2)]
    pub(crate) reads: Vec<PathBuf>,
}
