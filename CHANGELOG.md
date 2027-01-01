# Changelog

## 0.11.1

See the [0.11.1 release notes](docs/releases/0.11.1.md).

### Changed

- `abundance.h5` is 16 to 18% smaller without bootstrap samples and 6% with 50, with the same values.
- Updated hdf5-pure to 0.49, mimalloc to 3.7, which needs less memory, and flate2, anyhow and thiserror. Results are identical.

## 0.11.0

See the [0.11.0 release notes](docs/releases/0.11.0.md).

### Added

- `quant --save-classes` writes the class counts of a sample to a small file, and `quant --from-classes` quantifies from such files
  without the reads. `--classes-only` maps the reads and writes only this file. `--all-strands` keeps the counts for all strand options. `kallistors classes` merges any number of files, makes
  dictionaries that files can share, and lists and exports samples. See [class files](docs/class-files.md).
- `quant --fragment-length-threads` fixes the sample of fragment lengths, so that results do not depend on the thread count.
- `run_info.json` records the fragment lengths and how they were sampled.
- `quant --bootstrap-matrix` writes bootstrap samples as one compressed matrix, less than half as large.
- Library: the module `classes`; `PseudoalignOptions::fragment_length_threads`; `write_abundance_h5_with` and `BootstrapLayout`;
  `write_json_with_settings`.

### Changed

- A bootstrap sample no longer depends on how many are requested. **Values differ slightly from 0.10.0.**
- Library: `PseudoalignOptions`, `BootstrapOptions` and `OrientationCounts` have new fields. With `BootstrapOptions::first`, samples can be
  computed in parts. Counting both orientations also works without a strand filter.

## 0.10.0

See the [0.10.0 release notes](docs/releases/0.10.0.md).

### Changed

- `quant -b 50` is 17 to 36 times as fast for human libraries on GENCODE and 4 times on the mature-plus-nascent reference
  (Apple M5, 8 threads). Bootstrap samples run on the default EM, several
  at a time in vector lanes and in single precision. Each group of connected transcripts stops when it has converged.
- Bootstrap samples start from random points instead of equal abundances, so that they show how uncertain the split between similar
  transcripts is. **Their values differ from earlier versions, also with the same seed.** `--classic` keeps the previous ones.
- `abundance.tsv` is the same with and without `-b`. Before, `-b` selected the classic engine.
- Library: `PreparedH5::write` takes bootstrap samples, and `timing::Stage` has the variant `Bootstrap`.

### Added

- Library: `bootstrap_counts_grouped`, `BootstrapOptions`, `BootstrapStart` and `QuantResult::from_counts`.

## 0.9.2

See the [0.9.2 release notes](docs/releases/0.9.2.md).

### Fixed

- Library: `em_quantify_grouped` stops at `QuantOptions::max_iter`. When it reached the limit before it converged, it did one
  update too many and set tiny abundances to zero; a limit of zero also ran an update. Contributed by cheezeeerd in
  [#4](https://github.com/deminden/kallistors/pull/4).

The command line and its results are unchanged.

## 0.9.1

See the [0.9.1 release notes](docs/releases/0.9.1.md).

### Fixed

- Indexes from Bioconda's kallisto 0.51.1 and 0.52.0 are read correctly. These builds store k-mers in 16 bytes instead of 8 and
  hash them differently. All earlier versions, up to 0.9.0, took them for 8 bytes. Mostly that ended in an error or a crash,
  but **with small sets of transcripts the counts could be wrong without a warning**: about a sixth of the minimizers
  were lost. `index-info` now prints `kmer_record_bytes`; compute results again if it is 16. Indexes from `kallistors index`
  and from kallisto's own releases have 8 and are not affected.
- Lookup tables that an earlier version wrote for such an index are recognized and not used.
- Builds of kallisto with records of 24 or 32 bytes are refused with an explanation.
- A damaged or incomplete index is an error. Sizes are checked against the file before memory is reserved; before, some
  damage led to a crash.
- Small bitmaps that are stored as runs are read completely. kallisto can write them, but none was found in an index.

### Changed

- Roaring bitmaps in indexes are read and written in Rust instead of with CRoaring. The files are byte-identical.
- mimalloc is a default feature. `default-features = false` builds the library and the program without any C code.

Results with other indexes are unchanged.

## 0.9.0

See the [0.9.0 release notes](docs/releases/0.9.0.md).

### Added

- Library: `pseudoalign_paired_bifrost_oriented_threaded` and `pseudoalign_single_end_bifrost_oriented_threaded` count
  equivalence classes for both library orientations in one mapping pass. Their `OrientationCounts` equal two more runs with
  `StrandSpecific::FR` and `StrandSpecific::RF`, and `OrientationCounts::unique_to_groups` sums the fragments that
  belong to a single gene.

The command line and all results are unchanged.

## 0.8.1

See the [0.8.1 release notes](docs/releases/0.8.1.md).

### Changed

- `index` and `index-tables` write lookup tables for graphs of up to 2.1 billion k-mers instead of 537 million. `quant`
  with a human mature-plus-nascent index was 3.2–3.6 times as fast as 0.8.0 (Apple M5, 8 threads). Results are unchanged.
- `bus` loads the tables for sequence-only FASTQ technologies with one cDNA read, such as 10x, and shares its k-mer
  cache between workers. It was about three times as fast with the same records.
- The transcript lists of a read from a repeat are intersected shortest first.

### Fixed

- `index` no longer fails when only the lookup tables cannot be written, for example on a full disk. It warns, removes
  the unfinished file and keeps the complete index.

## 0.8.0

See the [0.8.0 release notes](docs/releases/0.8.0.md).

### Changed

- `quant` has a new default engine. It was 2.2-3.1 times as fast as 0.7.0 on paired-end and
  3.1-3.7 times on single-end reads (two GENCODE v50 libraries, 8 threads, Apple M5), with less
  memory. Equivalence classes were identical in all validated libraries; estimated counts differed
  by at most 1.5e-8 reads.
- `quant --classic` runs the engine of 0.7. `--bias` and `--bootstrap-samples` select it by themselves.
- `index` also writes lookup tables, `<index>.tables`, that `quant` loads instead of building them.
  They roughly double the disk space of an index and take about 17% more time to build;
  `--no-tables` leaves them out. The index file is unchanged.
- Dependencies are updated to their latest stable versions, except mimalloc: version 3 made
  `quant` 5-12% slower in CPU cycles, so 0.1.52 stays.

### Fixed

- Indexes that kallisto built with a D-list (`kallisto index --d-list`) can be loaded. Earlier versions
  stopped with an error. All k-mers of a read are compared with the D-list, as in kallisto.

### Added

- `index-tables` writes the tables for an existing index.
- Library: `em_quantify_grouped`, `effective_lengths`, `PreparedH5`, `write_index_tables`,
  `load_with_tables`, `index_tables_path`, and the option `PseudoalignOptions::reuse_repeated_reads`.

## 0.7.1

See the [0.7.1 release notes](docs/releases/0.7.1.md).

- New `MappingSession` and `MappingWorker` give Rust callers that map reads on their own
  threads the shared match cache, graph k-mer filter and prefetching of the threaded
  pipelines, while keeping each read's equivalence class.
- One EM unit test compared the sign bit of NaN sums, which Rust does not define, and failed
  in optimized builds. It now accepts any NaN.

## 0.7.0

See the [0.7.0 release notes](docs/releases/0.7.0.md).

### Performance

- Estimated 1.25x faster paired-end and 1.17x faster single-end quantification than 0.6.4
  (geometric means of four GENCODE v50 libraries at 8 threads on an Apple M5). Workers share
  one lock-free match cache; a graph k-mer filter precedes the full lookup
  (skipped above 2^29 graph k-mers and for BUS); MPHF probes are
  batched and prefetched; index decoding overlaps; size-tagged gzip members decode in
  parallel; and EM runs in one pass with less working memory.
- Peak RSS at 8 threads is higher than in 0.6.4 for most of these libraries: up to 3.2 GiB,
  from 2.3-2.6 GiB.

### API

- New `readkit` feature: `pseudoalign_paired_batches_threaded` and
  `pseudoalign_single_end_batches_threaded` map reads from a readkit `BatchSource`, moving
  each batch's sequence buffers into the pipeline without a copy. `io::readkit` converts
  batches by move or copy.
- `PackedSeqBatch::from_parts` builds a sequence batch over an existing buffer.
- `Error::Source` carries a caller-supplied source's error with its own type.

## 0.6.4

- Add `quant --batch` to quantify multiple samples with one prepared index and separate
  outputs. See the [0.6.4 release notes](docs/releases/0.6.4.md).

## 0.6.3

- Stream concatenated gzip FASTA during index construction and reject corrupt or truncated
  members before writing the index.
- Update direct dependencies and refresh the lockfile while retaining Rust 1.97 support.
- Share CLI argument definitions, minimizer diagnostics and BUS test fixtures.

See the [0.6.3 release notes](docs/releases/0.6.3.md).

## 0.6.2

### Reproducibility

- Make the paired fragment-length sample independent of worker timing. Logical buffers are
  numbered in input order, and each receives the quota a shared counter gives when the
  workers run in step. For a fixed input, goal and thread count, every run now samples the
  same observations. Previously the sample, and through effective lengths every abundance,
  could change between multithreaded runs. Contributed by David Holtz (drbh) in
  [#1](https://github.com/deminden/kallistors/pull/1).

See the [0.6.2 release notes](docs/releases/0.6.2.md).

## 0.6.1

### Correctness and compatibility

- Match original kallisto's failed-jump recovery in both the general and fast scanners:
  probe the next valid k-mer once, then resume ordinary lookup. Keep the probe pending
  across invalid bases. This preserves later conflicting hits that can reject a read or pair.
- Add the real TT-seq pair `SRR10919051.4665298` as a regression for both scanner traces
  and paired mapping at one and eight threads.

See the [0.6.1 release notes](docs/releases/0.6.1.md).

## 0.6.0

### Correctness and compatibility

- Prevent Windows MSVC debug CLI startup from overflowing the default main-thread stack.
  Reserve 8 MiB for the executable without changing worker stacks or library callers.

- Load transcript orientation annotations for explicit BUS strand filtering, including
  single-cDNA FASTQ, paired technologies and BAM input. Preserve the compact unstranded path.
  Apply the same annotation requirement in read diagnostics, and correct reverse-complement
  lookup in the optional direct-kmer diagnostic scanner.
- Advance ambiguous jump/midpoint probes to the next valid k-mer as original kallisto does,
  preserving mature/nascent EC membership and paired alignment.
- Preserve paired strand filtering, reverse-unitig backoff matches and abundant-node EC
  associations when serialized Bifrost hash-table order changes.
- Reject empty ECs in BUS output when incompatible transcript hits collapse the read
  intersection. Preserve the rejection trace without emitting a mapping or inflating counts.
- Match original kallisto's paired fragment-sampling goal of 10,000 observations and 8 MiB
  combined-sequence buffers. Workers may overshoot; every read contributes to EC counts.
  `--fragment-length-samples 0` collects all qualifying observations.
- Preserve v13 index compatibility and kallisto-style output schemas. Bound HDF5 chunks to
  16,384 elements and validate complete output with native HDF5.

### Speed and memory

- Share requested bootstrap workers between independent samples and large within-sample
  components, including a single sample. Retain the original seed sequence, result order,
  full-target prior and exact ordered equations. Reuse compact IDs in large scalar samples,
  omit unobservable convergence counts and sequence TSV/bootstrap work within the worker budget.
- Sample exact SplitMix chunks in the existing pool with a serial replay on any rejected
  candidate. Serial callers can share a bounded exact inverse-CDF table and batched draws;
  larger libraries retain the compact search directory. Preserve every draw and RNG state.
- Accelerate large-reference loading with batched exact lookups, compact fingerprint and
  annotation storage, and bounded ordered parallel positional decoding. Reuse complete
  immutable EC-pair intersections within mapping invocations, retaining exact multiset
  semantics, serial fallbacks, index compatibility and worker limits.
- Accelerate single-cDNA BUS counting with incremental exact minimizer hashes,
  bounded conservative candidate directories, compact rank words and inline read-cache keys.
  Preserve ordered verification and rescue, complete cache-key checks and index serialization.
- Extend ordered parallel BUS counting to compound/synthetic barcodes, tagged
  layouts, paired FASTQ and ordinary BAM input. Retain complete paired BUS
  fragment histograms and omit unused diagnostic traces and BAM quality arrays.
- Keep ordinary stranded ECs borrowed through orientation filtering, use packed
  positional graphs for stranded counting, and switch to lighter counting when
  bias sampling is complete. Preserve comprehensive strand filters and exact
  fragment/bias sampling semantics.
- Decode gzip with directly buffered Rust `zlib-rs`, retaining CRC, multi-member and truncation
  checks. Use synchronous sequence-only parsing for single-thread paired counting.
- Load packed graph/EC data with compact minimizer metadata and deferred transcript names.
  Reuse exact query hashes, conservative all-anchor fingerprints and collision-checked caches.
  Borrow unchanged ECs through paired counting after fragment sampling.
- Reduce single-end memory with packed positional loading, lossless compact position groups,
  shared positional/mapping EC lists and block bounds, tightly owned block arrays, bounded
  prefetch and shared worker EC keys. Derive strand summaries from raw positions and select
  narrower descriptors only when exact bounds prove they fit. Preserve the supplied fragment
  model, complete coordinate range, exact EC membership, strand-aware loading and bias correction.
- Dispatch compact position packing once per block. Borrow annotation-block ranges and stop
  fragment-position searches at the first valid coordinate. Filter owned ECs in place and store
  shared immutable EC keys without spare capacity.
- Fold ordinary single-end ECs while scanning, retaining first/best placement without a full
  hit list. Keep unchanged ECs borrowed through fragment filtering and copy new counted keys.
  Use smaller single-end batches to bound live input storage and improve worker balance.
- Bound queued reads and share complete worker EC keys. Release graph storage before EM.
  Adapt EM scheduling to graph work: keep small components local and share dominant components
  across the same worker pool. Preserve scalar arithmetic order, stopping rules and the final
  update. Share compact components and exact witness scheduling with eligible bias-corrected
  runs, resetting certificates at model refreshes. Skip repeated bitwise fixed work and incoming
  sums whose positive-zero result is proved from finite operands; retain every denominator.
- Compute independent bias effective-length rescales through the existing requested pool,
  sharing one equation implementation across serial and parallel scheduling. Keep histograms,
  normalization and each transcript's contribution order unchanged.
- Release completed mapping storage before loading bias sequences. Borrow requested header
  keys and assign sequence buffers directly to output slots, preserving duplicate/missing-name
  behavior and complete UTF-8 validation without retaining a second name table.
- Build indexes with byte-proven repeat-window exclusion, bounded packed collections, parallel
  radix sorting and batched exact edge lookups. Compact graph/EC scratch and retire completed
  allocations before later stages. Preserve ordered graph claims, all minimizer ties and
  deterministic serialization.
- Adapt large-reference construction with exact four-byte relative edge ranks, five-byte keys
  packed before topology, and a prefix-owned conservative rejection filter. Verify every admitted
  key exactly; preserve existing small-reference paths and full-domain fallbacks.
- Replace dense large-reference walk locations with exact full-word landmarks, including internal
  transcript starts. Batch graph probes, compact join records, and retire completed bitmap/MPHF
  scratch before later allocations. Preserve ordered claims and byte-identical indexes.
- Use one requested worker pool throughout construction. Report exclusive build stages,
  separate MPHF construction from writing and include final cleanup in the internal total.
- Format TSV in bounded ordered chunks and overlap TSV/HDF5 output when threaded. Use
  lower DEFLATE effort for HDF5 output, trading larger compressed files for less writing work
  while preserving every native dataset, type, shape and numeric value.
- Process ordinary single-cDNA BUS layouts with bounded packed input, concurrent decoding,
  ordered parallel counting and the shared compact mapping index. Borrow unchanged ECs and
  omit unused placement traces. Overlap mapping with ordered BUS output and reuse full-key
  cDNA answers across workers and lanes using bounded storage. Stream transcript names and
  allocate length statistics only for long reads. Preserve extended-mode processing, exact
  record counts and read-limit boundaries even when unread trailing FASTQ data is malformed.

### Maintenance and requirements

- Separate graph construction, packed index loading, fast matching, EM work, fragment/bias
  models, bootstraps and BUS configuration/input into focused private modules. Keep public APIs,
  arithmetic order, scanner candidate order and storage layouts unchanged. Share single-end
  fragment/strand filtering across serial and batched counting.
- Extract diagnostics, quantification writers and BUS genome/BAM output into focused modules.
  Consolidate overlapping tests and benchmark scripts; retain distinct regressions and exact
  EC checks. Documentation describes current behavior and current release measurements.
- Provide checksum-verified ENA retrieval, fastp trimming, GENCODE v50 ALL/protein-coding
  preparation and official Pachter Lab mature-plus-nascent references. Shared benchmark tools
  record complete runs, phases, peak memory, EC parity, native HDF5 and abundance checks.
- Add complete 10x PBMC v3 retrieval and barcode-preserving transcript trimming. Compare
  complete BUS counts and shared bustools-corrected gene/UMI matrices independently of timing.
- Require Rust 1.97 or newer. Source builds use `target-cpu=native`; CI and release binaries
  use `target-cpu=generic`. Add `strength_reduce 0.2.4` for exact precomputed divisors.
- Remove inactive workspace lint tables and a stale dead-code annotation. Retain the legacy
  `--kallisto-sparse-hits` option as an explicit compatibility no-op. Strict workspace Clippy
  checks remain part of the development workflow.
- Rust callers with exhaustive `PseudoalignOptions` literals must include
  `fragment_length_samples` and `match_cache_size`; `..PseudoalignOptions::default()` selects
  the sampling goal and automatic cache budget.
- Keep ordinary CLI help focused while retaining developer diagnostics by name. Add a compact
  package README, inherited author metadata, portable mapping commands and automated
  documentation/script checks. Expand CI to supported operating systems and the minimum Rust
  version, and exercise release binaries before upload.
- Retire stale benchmark publishers and reject duplicate, missing or undeclared trial records
  before a dependent comparison starts. Preserve completed benchmark evidence separately.

See the [release notes](docs/releases/0.6.0.md), [current benchmarks](docs/benchmarks.md),
[sampling behavior](docs/fragment_length_sampling.md) and [compatibility limits](docs/compatibility.md).
