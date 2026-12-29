pub mod bus;
pub mod classes;
pub mod ec_compare;
pub mod ec_export;
pub mod ec_from_index;
pub mod ec_stats;
pub mod index;
pub mod index_ec_dump;
pub mod index_info;
pub mod minimizer_bitmap_scan;
pub mod minimizer_lookup;
pub mod minimizer_mphf_keys;
pub mod minimizer_unitig_mphf_check;
pub mod pseudoalign;
pub mod quant;
pub mod trace_compare;
pub mod trace_reads;
pub mod transcript_lookup;
pub mod unitig_window;
pub mod version;

use kallistors::pseudoalign::{FragmentFilter, PseudoalignOptions, StrandSpecific};

#[derive(Debug, Clone, Copy, clap::ValueEnum)]
enum Strand {
    Unstranded,
    Forward,
    Reverse,
}

impl From<Strand> for kallistors::pseudoalign::Strand {
    fn from(strand: Strand) -> Self {
        match strand {
            Strand::Unstranded => Self::Unstranded,
            Strand::Forward => Self::Forward,
            Strand::Reverse => Self::Reverse,
        }
    }
}

#[derive(Debug, Default, clap::Args)]
#[group(skip)]
struct MappingArgs {
    #[arg(long)]
    kallisto_enum: bool,
    #[arg(long)]
    kallisto_strict: bool,
    #[arg(long)]
    kallisto_local_fallback: bool,
    #[arg(long)]
    kallisto_fallback: bool,
    #[arg(long)]
    discard_special_only: bool,
    #[arg(long)]
    skip_overcrowded_minimizer: bool,
    #[arg(long)]
    kallisto_direct_kmer: bool,
    #[arg(long)]
    kallisto_bifrost_find: bool,
    #[arg(long, hide = true, help = "Legacy compatibility option; has no effect")]
    kallisto_sparse_hits: bool,
}

impl MappingArgs {
    fn options(&self) -> PseudoalignOptions {
        PseudoalignOptions {
            kallisto_enum: self.kallisto_enum,
            kallisto_strict: self.kallisto_strict,
            kallisto_local_fallback: self.kallisto_local_fallback,
            kallisto_fallback: self.kallisto_fallback,
            discard_special_only: self.discard_special_only,
            skip_overcrowded_minimizer: self.skip_overcrowded_minimizer,
            kallisto_direct_kmer: self.kallisto_direct_kmer,
            kallisto_bifrost_find: self.kallisto_bifrost_find,
            kallisto_sparse_hits: self.kallisto_sparse_hits,
            ..PseudoalignOptions::default()
        }
    }
}

#[derive(Debug, clap::Args)]
#[group(skip)]
struct ReadAlignmentArgs {
    #[arg(long)]
    single_overhang: bool,
    #[arg(long, default_value_t = 1)]
    min_range: usize,
    #[arg(long)]
    union: bool,
    #[arg(long)]
    no_jump: bool,
    #[arg(long)]
    dfk_onlist: bool,
    #[arg(long)]
    fr_stranded: bool,
    #[arg(long)]
    rf_stranded: bool,
}

impl ReadAlignmentArgs {
    fn options(&self, mapping: &MappingArgs) -> anyhow::Result<PseudoalignOptions> {
        Ok(PseudoalignOptions {
            min_range: self.min_range,
            do_union: self.union,
            dfk_onlist: self.dfk_onlist,
            no_jump: self.no_jump,
            strand_specific: strand_specific(self.fr_stranded, self.rf_stranded)?,
            ..mapping.options()
        })
    }

    fn fragment_filter(&self, fragment_length: Option<f64>) -> Option<FragmentFilter> {
        fragment_length
            .filter(|&length| length > 0.0)
            .map(|length| FragmentFilter {
                fragment_length: length as u32,
                single_overhang: self.single_overhang,
            })
    }
}

fn strand_specific(fr: bool, rf: bool) -> anyhow::Result<Option<StrandSpecific>> {
    match (fr, rf) {
        (true, true) => anyhow::bail!("--fr-stranded and --rf-stranded are mutually exclusive"),
        (true, false) => Ok(Some(StrandSpecific::FR)),
        (false, true) => Ok(Some(StrandSpecific::RF)),
        (false, false) => Ok(None),
    }
}

/// Open reads for a run with this many threads. A single one also decodes them.
fn open_reads(
    path: &std::path::Path,
    threads: usize,
) -> kallistors::Result<kallistors::io::FastqReader<kallistors::io::FastqInput>> {
    kallistors::io::open_fastq_reader_with(path, (threads <= 1).then_some(0))
}

fn or_dash(value: Option<impl ToString>) -> String {
    value.map_or_else(|| "-".into(), |value| value.to_string())
}

fn env_flag(name: &str) -> bool {
    std::env::var(name)
        .ok()
        .map(|v| {
            let v = v.trim();
            v == "1"
                || v.eq_ignore_ascii_case("true")
                || v.eq_ignore_ascii_case("yes")
                || v.eq_ignore_ascii_case("on")
        })
        .unwrap_or(false)
}

pub fn investigation_options_from_env() -> kallistors::pseudoalign::InvestigationOptions {
    kallistors::pseudoalign::InvestigationOptions {
        trace_fast_path: env_flag("KALLISTORS_TRACE_FAST_PATH"),
        bounded_incremental_scan: env_flag("KALLISTORS_FAST_DELTA_BOUNDED_INCREMENTAL_SCAN"),
        faster_probe_state: env_flag("KALLISTORS_FAST_DELTA_PROBE_STATE"),
        altered_hit_bookkeeping: env_flag("KALLISTORS_FAST_DELTA_HIT_BOOKKEEPING"),
        candidate_reuse: env_flag("KALLISTORS_FAST_DELTA_CANDIDATE_REUSE"),
    }
}

// Retain nested blocks for positional filters, diagnostics and alternate scanners.
// Ordinary counting uses the same flat EC values and jump bounds without a duplicate graph.
// Packed graph bases retain the same positional annotations for ordinary
// fragment and strand filters. Diagnostics and alternate scanners stay full.
fn use_packed_positions(
    load_positional_info: bool,
    options: kallistors::pseudoalign::PseudoalignOptions,
    debug: bool,
) -> bool {
    (load_positional_info || options.strand_specific.is_some())
        && !debug
        && !options.bias
        && !options.kallisto_direct_kmer
        && !options.kallisto_fallback
        && !options.do_union
        && !options.dfk_onlist
        && !options.no_jump
        && !options.kallisto_enum
        && !options.kallisto_strict
        && !options.kallisto_local_fallback
        && !options.discard_special_only
        && !options.kallisto_bifrost_find
        && !options.investigation.any_enabled()
}
/// The command an index is loaded for, which selects its packed counting layout.
enum IndexUse {
    Mapping,
    Quant,
    Bus,
}
fn build_mapping_index(
    path: &std::path::Path,
    load_positional_info: bool,
    threads: usize,
    options: kallistors::pseudoalign::PseudoalignOptions,
    debug: bool,
) -> kallistors::Result<kallistors::pseudoalign::BifrostIndex> {
    if use_packed_positions(load_positional_info, options, debug) {
        return kallistors::pseudoalign::build_bifrost_index_positional_packed_threaded(
            path, threads, false,
        );
    }
    build_mapping_index_impl(
        path,
        load_positional_info,
        threads,
        options,
        debug,
        IndexUse::Mapping,
    )
}
fn build_quant_index(
    path: &std::path::Path,
    load_positional_info: bool,
    threads: usize,
    options: kallistors::pseudoalign::PseudoalignOptions,
    use_tables: bool,
    fragment_length: Option<u32>,
) -> kallistors::Result<kallistors::pseudoalign::BifrostIndex> {
    if use_tables
        && use_packed_positions(true, options, false)
        && let Some(index) = kallistors::pseudoalign::load_with_tables(
            path,
            fragment_length.filter(|_| load_positional_info),
            options,
            threads,
        )?
    {
        return Ok(index);
    }
    if use_packed_positions(load_positional_info, options, false) {
        return kallistors::pseudoalign::build_bifrost_index_positional_packed_threaded(
            path,
            threads,
            !options.bias,
        );
    }
    build_mapping_index_impl(
        path,
        load_positional_info,
        threads,
        options,
        false,
        IndexUse::Quant,
    )
}
/// Say how to get tables for an index that has none but could.
fn suggest_tables(
    command: &str,
    path: &std::path::Path,
    index: &kallistors::pseudoalign::BifrostIndex,
) {
    if !kallistors::pseudoalign::index_tables_path(path).exists() && index.supports_tables() {
        eprintln!(
            "[{command}] this runs faster after: kallistors index-tables -i {}",
            path.display()
        );
    }
}
/// Load an index for BUS counting: with the tables beside it if there are any and `use_tables`,
/// else the `quant` layouts without the k-mer filter.
fn build_bus_index(
    path: &std::path::Path,
    threads: usize,
    options: kallistors::pseudoalign::PseudoalignOptions,
    use_tables: bool,
) -> kallistors::Result<kallistors::pseudoalign::BifrostIndex> {
    if use_tables
        && let Some(index) =
            kallistors::pseudoalign::load_with_tables(path, None, options, threads)?
    {
        return Ok(index);
    }
    if use_packed_positions(false, options, false) {
        return kallistors::pseudoalign::build_bifrost_index_bus_packed_threaded(
            path, true, threads,
        );
    }
    build_mapping_index_impl(path, false, threads, options, false, IndexUse::Bus)
}
fn build_mapping_index_impl(
    path: &std::path::Path,
    load_positional_info: bool,
    threads: usize,
    options: kallistors::pseudoalign::PseudoalignOptions,
    debug: bool,
    index_use: IndexUse,
) -> kallistors::Result<kallistors::pseudoalign::BifrostIndex> {
    use kallistors::pseudoalign::*;
    let load_positional_info = load_positional_info || options.strand_specific.is_some();
    if options.kallisto_direct_kmer {
        build_bifrost_index_with_kmer_pos(path, load_positional_info)
    } else if options.kallisto_fallback {
        build_bifrost_index_with_positions_and_kmer(path, load_positional_info)
    } else if load_positional_info
        || debug
        || options.strand_specific.is_some()
        || options.do_union
        || options.dfk_onlist
        || options.no_jump
        || options.kallisto_enum
        || options.kallisto_strict
        || options.kallisto_local_fallback
        || options.discard_special_only
        || options.kallisto_bifrost_find
        || options.investigation.any_enabled()
    {
        build_bifrost_index_with_positions_threaded(path, load_positional_info, threads)
    } else if options.bias {
        build_bifrost_index_quant_threaded(path, false, threads)
    } else {
        match index_use {
            IndexUse::Mapping => build_bifrost_index_quant_packed_threaded(path, threads),
            IndexUse::Quant => build_bifrost_index_quant_deferred_threaded(path, threads),
            IndexUse::Bus => build_bifrost_index_bus_packed_threaded(path, false, threads),
        }
    }
}
