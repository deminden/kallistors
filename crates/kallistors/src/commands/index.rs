use std::path::PathBuf;

use anyhow::{Context, Result};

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
