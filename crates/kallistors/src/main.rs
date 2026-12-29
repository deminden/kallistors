use anyhow::Result;
use clap::{Parser, Subcommand};

mod commands;

#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL_ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Debug, Parser)]
#[command(
    name = "kallistors",
    version,
    about = "Transcriptome indexing, RNA-seq quantification and single-cell BUS processing",
    after_help = "Developer diagnostics remain available by name; see https://github.com/deminden/kallistors/blob/main/docs/development.md."
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Debug, Subcommand)]
enum Commands {
    #[command(about = "Show the kallistors version")]
    Version,
    #[command(about = "Build a kallisto-compatible transcriptome index")]
    Index(commands::index::Args),
    #[command(
        about = "Write lookup tables beside an index that has none, for quicker loading by quant"
    )]
    IndexTables {
        #[arg(short = 'i', long)]
        index: std::path::PathBuf,
        #[arg(short = 't', long, default_value_t = 1)]
        threads: usize,
    },
    #[command(about = "Inspect index metadata and transcript counts")]
    IndexInfo {
        #[arg(long)]
        index: std::path::PathBuf,
    },
    #[command(hide = true, about = "dump index EC blocks in a kallisto-like format")]
    IndexEcDump {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        out: std::path::PathBuf,
        #[arg(long, default_value_t = 1000)]
        limit: usize,
        #[arg(long)]
        unitig_list: Option<std::path::PathBuf>,
    },
    #[command(
        hide = true,
        about = "dump unitig sequence windows for minimizer positions"
    )]
    UnitigWindow {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        positions: std::path::PathBuf,
        #[arg(long)]
        minimizer: std::path::PathBuf,
        #[arg(long)]
        out: std::path::PathBuf,
    },
    #[command(hide = true, about = "inspect a kallisto EC text file")]
    EcStats {
        #[arg(long)]
        ec: std::path::PathBuf,
    },
    #[command(hide = true, about = "rewrite EC text file in canonical order")]
    EcExport {
        #[arg(long)]
        ec: std::path::PathBuf,
        #[arg(long)]
        out: std::path::PathBuf,
    },
    #[command(hide = true, about = "compare two EC text files")]
    EcCompare {
        #[arg(long)]
        a: std::path::PathBuf,
        #[arg(long)]
        b: std::path::PathBuf,
    },
    #[command(hide = true, about = "extract EC list from index")]
    EcFromIndex {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        out: std::path::PathBuf,
    },
    #[command(about = "Map reads to counted transcript equivalence classes")]
    Pseudoalign(commands::pseudoalign::Args),
    #[command(about = "Quantify transcript abundance from paired-end or single-end reads")]
    Quant(commands::quant::QuantArgs),
    /// Merge, inspect and export files of class counts, and make dictionaries
    #[command(subcommand)]
    Classes(commands::classes::Command),
    #[command(about = "Generate BUS files for single-cell data")]
    Bus(commands::bus::BusArgs),
    #[command(hide = true, about = "map transcript ids to names from index")]
    TranscriptLookup {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        ids: Option<std::path::PathBuf>,
        #[arg(long)]
        hits: Option<std::path::PathBuf>,
        #[arg(long)]
        out: Option<std::path::PathBuf>,
    },
    #[command(hide = true, about = "trace per-read EC decisions")]
    TraceReads(commands::trace_reads::Args),
    #[command(
        hide = true,
        about = "compare baseline vs fast-path traces on selected reads"
    )]
    TraceCompare(commands::trace_compare::Args),
    #[command(hide = true, about = "lookup minimizer in MPH index")]
    MinimizerLookup {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        minimizer: String,
    },
    #[command(hide = true, about = "scan minimizer bitmaps for a specific sequence")]
    MinimizerBitmapScan {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        minimizer: String,
        #[arg(long)]
        out: Option<std::path::PathBuf>,
        #[arg(long, default_value_t = 1000)]
        limit: usize,
    },
    #[command(
        hide = true,
        about = "check MPH hits for minimizers in selected unitigs"
    )]
    MinimizerUnitigMphfCheck {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        unitigs: std::path::PathBuf,
        #[arg(long)]
        out: Option<std::path::PathBuf>,
    },
    #[command(hide = true, about = "dump MPHF final-hash key list")]
    MinimizerMphfKeys {
        #[arg(long)]
        index: std::path::PathBuf,
        #[arg(long)]
        out: std::path::PathBuf,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.command {
        Commands::Version => commands::version::run(),
        Commands::Index(args) => commands::index::run(args),
        Commands::IndexTables { index, threads } => {
            commands::index::write_tables(&index, threads)?;
            Ok(())
        }
        Commands::IndexInfo { index } => commands::index_info::run(&index),
        Commands::IndexEcDump {
            index,
            out,
            limit,
            unitig_list,
        } => commands::index_ec_dump::run(&index, &out, limit, unitig_list.as_deref()),
        Commands::UnitigWindow {
            index,
            positions,
            minimizer,
            out,
        } => commands::unitig_window::run(&index, &positions, &minimizer, &out),
        Commands::EcStats { ec } => commands::ec_stats::run(&ec),
        Commands::EcExport { ec, out } => commands::ec_export::run(&ec, &out),
        Commands::EcCompare { a, b } => commands::ec_compare::run(&a, &b),
        Commands::EcFromIndex { index, out } => commands::ec_from_index::run(&index, &out),
        Commands::MinimizerLookup { index, minimizer } => {
            commands::minimizer_lookup::run(index, minimizer)
        }
        Commands::MinimizerBitmapScan {
            index,
            minimizer,
            out,
            limit,
        } => commands::minimizer_bitmap_scan::run(index, minimizer, out, limit),
        Commands::MinimizerUnitigMphfCheck {
            index,
            unitigs,
            out,
        } => commands::minimizer_unitig_mphf_check::run(index, unitigs, out),
        Commands::MinimizerMphfKeys { index, out } => {
            commands::minimizer_mphf_keys::run(index, out)
        }
        Commands::Pseudoalign(args) => commands::pseudoalign::run(args),
        Commands::Quant(args) => commands::quant::run(args),
        Commands::Classes(command) => commands::classes::run(command),
        Commands::Bus(args) => commands::bus::run(args),
        Commands::TranscriptLookup {
            index,
            ids,
            hits,
            out,
        } => commands::transcript_lookup::run(
            &index,
            ids.as_deref(),
            hits.as_deref(),
            out.as_deref(),
        ),
        Commands::TraceReads(args) => commands::trace_reads::run(args),
        Commands::TraceCompare(args) => commands::trace_compare::run(args),
    }
}

#[cfg(test)]
mod cli_tests {
    use super::*;
    use kallistors::pseudoalign::MatchCacheSize;

    #[test]
    fn bulk_commands_accept_and_validate_match_cache_budgets() {
        for command in ["quant", "pseudoalign"] {
            let base = if command == "quant" {
                vec![
                    "kallistors",
                    "quant",
                    "-i",
                    "index",
                    "-o",
                    "out",
                    "reads.fq",
                ]
            } else {
                vec![
                    "kallistors",
                    "pseudoalign",
                    "--index",
                    "index",
                    "--out",
                    "out",
                    "--reads",
                    "reads.fq",
                ]
            };
            let size = |args: Vec<&str>| match Cli::try_parse_from(args).unwrap().command {
                Commands::Quant(args) => args.match_cache_size,
                Commands::Pseudoalign(args) => args.match_cache_size,
                _ => unreachable!(),
            };
            assert_eq!(size(base.clone()), MatchCacheSize::AUTO);
            for (text, expected) in [
                ("auto", MatchCacheSize::AUTO),
                ("256KiB", MatchCacheSize::from_bytes(256 << 10).unwrap()),
            ] {
                let mut args = base.clone();
                args.extend(["--match-cache-size", text]);
                assert_eq!(size(args), expected);
            }
            if usize::BITS >= 64 {
                let mut args = base.clone();
                args.extend(["--match-cache-size", "4GiB"]);
                assert_eq!(size(args), MatchCacheSize::from_bytes(4 << 30).unwrap());
            }
            for invalid in ["0", "1.5GiB", "4bananas"] {
                let mut args = base.clone();
                args.extend(["--match-cache-size", invalid]);
                assert!(Cli::try_parse_from(args).is_err());
            }
        }
    }
}
