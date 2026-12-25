use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result};
use kallistors::Error;

#[derive(Debug, clap::Args)]
#[group(skip)]
pub struct Args {
    #[arg(short = 'i', long = "index")]
    output: PathBuf,
    #[arg(short = 'k', long = "kmer-size", default_value_t = 31)]
    k: usize,
    #[arg(short = 'm', long = "min-size")]
    minimizer_len: Option<usize>,
    #[arg(short = 't', long = "threads", default_value_t = 1)]
    threads: usize,
    #[arg(long)]
    timings: bool,
    #[arg(long)]
    make_unique: bool,
    #[arg(long)]
    aa: bool,
    #[arg(short = 'e', long = "ec-max-size", default_value_t = -1)]
    ec_max_size: i32,
    /// Do not write the lookup tables that quant loads instead of building them.
    #[arg(long)]
    no_tables: bool,
    #[arg(required = true)]
    fasta: Vec<PathBuf>,
}

pub fn run(args: Args) -> Result<()> {
    let options = kallistors::index::IndexBuildOptions {
        k: args.k,
        g: args.minimizer_len,
        threads: args.threads,
        make_unique: args.make_unique,
        ec_max_size: args.ec_max_size,
        aa: args.aa,
    };
    let timings_enabled = args.timings || std::env::var_os("KALLISTORS_TIMINGS").is_some();
    let report = kallistors::index::build_index_with_report(&args.output, &args.fasta, options)
        .with_context(|| format!("failed to build index {}", args.output.display()))?;
    if timings_enabled {
        print_timings(&report);
    }
    if args.no_tables {
        return Ok(());
    }
    match write_tables(&args.output, args.threads) {
        Err(Error::UnsupportedFeature(_)) => {
            eprintln!("[index] quant builds its lookup tables for this kind of index");
            Ok(())
        }
        // The index is complete and works without them.
        Err(error) => {
            eprintln!(
                "[index] warning: the index is complete, but its lookup tables could not be written: \
                 {error}. quant works without them; to add them: kallistors index-tables -i {}",
                args.output.display()
            );
            Ok(())
        }
        Ok(()) => Ok(()),
    }
}

/// Write the lookup tables beside an index.
pub fn write_tables(index: &Path, threads: usize) -> kallistors::Result<()> {
    let start = Instant::now();
    let size = kallistors::pseudoalign::write_index_tables(index, threads)?;
    eprintln!(
        "[index] lookup tables: {} ({size} bytes, {:.1?})",
        kallistors::pseudoalign::index_tables_path(index).display(),
        start.elapsed()
    );
    Ok(())
}

fn print_timings(report: &kallistors::index::IndexBuildReport) {
    eprintln!("[index-build]");
    eprintln!("transcripts\t{}", report.transcripts);
    eprintln!("unitigs\t{}", report.unitigs);
    eprintln!("kmers\t{}", report.kmers);
    eprintln!("minimizers\t{}", report.minimizers);
    eprintln!("edge_scratch_bytes\t{}", report.edge_scratch_bytes);
    eprintln!("[timings]");
    eprintln!("fasta_parse\t{:.6}", report.fasta_parse.as_secs_f64());
    eprintln!("graph_build\t{:.6}", report.graph_build.as_secs_f64());
    eprintln!("ec_build\t{:.6}", report.ec_build.as_secs_f64());
    eprintln!("minimizer_mphf\t{:.6}", report.minimizer_mphf.as_secs_f64());
    eprintln!("write\t{:.6}", report.write.as_secs_f64());
    eprintln!("total\t{:.6}", report.total.as_secs_f64());
}
