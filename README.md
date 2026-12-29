# kallistors

A high-performance Rust implementation of kallisto-style pseudoalignment and RNA-seq transcript quantification.

## At a glance

- **Fastest measured full quantification**: on the GENCODE v50 datasets at eight threads, paired-end
  quantification is **21–29× faster** and single-end **38–56× faster** than original kallisto, and
  **7.9–23.3× faster** than Salmon and piscem + piscem-infer.
- **Bootstraps in seconds**: with 30 bootstrap samples, quantification of a muscle library is **114×** (paired-end)
  and **152×** (single-end) **faster** than original kallisto at eight threads.
- **From transcriptome to nascent RNA with the same commands**: on the much larger mature-plus-nascent
  reference it is **10.4–14.9× faster** than original kallisto.
- **Single-cell**: 10x PBMC reads to a gene matrix **6.1× faster** than with original kallisto.
- Builds kallisto v13-compatible transcriptome indexes **9.6× faster** than original kallisto,
  including lookup tables that let `quant` load a GENCODE index in about 0.1 s. Also loads existing
  compatible indexes.
- Writes kallisto-style `abundance.tsv`, `run_info.json`, and default `abundance.h5` output.
- **Quantify again without the reads**: an optional [class file](docs/class-files.md) of 0.7 to 3 MB for most human samples gives the same
  abundances and bootstrap samples as the reads. Thousands of samples can share one file.
- Supports single-cell BUS workflows, including supported BAM input and output modes.
- Uses memory-efficient storage, exact-match caching and efficient parallel processing.

## Full quantification compared with other tools

Latest available measurements on the same Apple Silicon machine, using matched prepared
reads and reference target sets. Read results use one warmup and
the median of three runs. Ratios are **comparator time / kallistors time**; above 1 means
kallistors finished sooner. Peak RSS is shown as **kallistors / comparator** in GiB.

kallistors is **version 0.8.1** in all rows. Later versions do not change the results or speed of `quant`
without bootstraps, `bus` and `index`, so these times were not measured again. Salmon, piscem and
alevin-fry were measured earlier, with kallistors 0.6.0 on the same machine, and were not rerun.

GENCODE quantification ranges cover the muscle and fibroblast libraries; mature-plus-nascent
quantification uses TT-seq. PE means paired-end; SE uses R1 only. Each row includes the complete
quantification or FASTQ-to-matrix workflow.

| Workload | Reference | Comparator | Time ratio · 1 thread | Time ratio · 8 threads | 8-thread peak RSS, GiB · current/comparator |
| --- | --- | --- | --- | --- | --- |
| PE quantification | GENCODE v50 | Salmon 2.8.0 sketch | 3.16–3.54× | 7.88–9.72× | 1.72–1.94 / 1.03–1.39 |
| PE quantification | GENCODE v50 | Salmon 2.8.0 selective alignment | 7.18–9.74× | 19.25–20.67× | 1.72–1.94 / 2.49–2.59 |
| PE quantification | GENCODE v50 | piscem 0.23.0 + piscem-infer 0.7.0 | 2.18–2.48× | 10.26–11.82× | 1.72–1.94 / 0.76–0.79 |
| SE quantification | GENCODE v50 | Salmon 2.8.0 sketch | 3.03–4.13× | 7.88–8.93× | 1.75–2.00 / 1.00–1.09 |
| SE quantification | GENCODE v50 | Salmon 2.8.0 selective alignment | 8.61–12.21× | 20.42–23.26× | 1.75–2.00 / 2.42–2.51 |
| SE quantification | GENCODE v50 | piscem 0.23.0 + piscem-infer 0.7.0 | 2.03–2.87× | 13.15–15.19× | 1.75–2.00 / 0.75–0.77 |
| PE quantification | Mature + nascent | Salmon 2.8.0 sketch | 2.43× | 5.12× | 8.86 / 3.30 |
| PE quantification | Mature + nascent | Salmon 2.8.0 selective alignment | 7.04× | 14.08× | 8.86 / 5.61 |
| PE quantification | Mature + nascent | piscem 0.23.0 + piscem-infer 0.7.0 | 1.79× | 4.89× | 8.86 / 3.22 |
| SE quantification | Mature + nascent | Salmon 2.8.0 sketch | 2.17× | 4.22× | 9.70 / 3.26 |
| SE quantification | Mature + nascent | Salmon 2.8.0 selective alignment | 9.30× | 18.24× | 9.70 / 5.57 |
| SE quantification | Mature + nascent | piscem 0.23.0 + piscem-infer 0.7.0 | 1.60× | 5.18× | 9.70 / 3.19 |
| PBMC FASTQ to matrix | GENCODE v50 | piscem 0.23.0 + alevin-fry 0.18.3 | — | 3.62× | 2.03 / 0.76 |

Full quantification includes mapping and native abundance inference/output. Salmon selective
alignment uses the transcript-only reference without genomic decoys; piscem bulk quantification
includes piscem-infer. PBMC matrix processing includes bustools for kallistors and alevin-fry
for piscem; the complete alevin-fry pipeline was measured at eight threads only.
Mapping policies, inference models and native outputs differ across tools.

See the [full Salmon/piscem comparison](docs/salmon-piscem-results.md#full-quantification) for
individual datasets, CPU/memory measurements, settings and reproducibility records of 0.6.0.
Mapping-only results have separate tables in the
[Fulgor/Themisto report](docs/mapping-comparison-results.md#mapping-command-medians) and the
[Salmon/piscem report](docs/salmon-piscem-results.md#native-mapping).

## Comparison with original kallisto

Compared with original **kallisto 0.52.0**, using the same prepared reads and original-built
indexes. Times below are **kallistors / original** in seconds; RSS is peak memory usage.
Bulk timings cover the full quantification command, including loading and output.
PBMC includes the same downstream bustools matrix pipeline. The rows with bootstraps are from
kallistors 0.10.0 ([individual runs](docs/bootstrap-0.10.0-results.json)), all other kallistors times from 0.8.1
([individual runs](docs/quantification-0.8.1-results.json)). The kallisto times for GENCODE at 8 threads without bootstraps
were measured with 0.8.0, the others with 0.6.0, all on the same machine.

| Workload | 1 thread, s · current / original | 8 threads, s · current / original | 1-thread time ratio | 8-thread time ratio · original/current | 8-thread peak RSS, GiB · current / original |
| --- | --- | --- | --- | --- | --- |
| Muscle · PE | 21.86 / 101.37 | 1.94 / 41.26 | 4.64× | 21.27× | 1.72 / 2.55 |
| Muscle · SE | 12.03 / 164.56 | 1.29 / 49.14 | 13.68× | 38.09× | 1.75 / 2.51 |
| Muscle · PE · 30 bootstraps | 24.78 / 879.61 | 2.67 / 303.66 | 35.50× | 113.7× | 1.71 / 3.13 |
| Muscle · SE · 30 bootstraps | 15.77 / 934.42 | 2.07 / 313.83 | 59.25× | 151.6× | 1.74 / 3.09 |
| Airway · PE | 70.53 / 315.29 | 5.82 / 165.89 | 4.47× | 28.50× | 1.92 / 2.83 |
| Airway · SE | 41.45 / 1011.02 | 4.00 / 223.40 | 24.39× | 55.85× | 1.99 / 2.80 |
| Fibroblast · PE | 139.74 / 536.59 | 8.53 / 189.75 | 3.84× | 22.25× | 1.94 / 2.79 |
| Fibroblast · SE | 75.96 / 1267.38 | 5.05 / 243.94 | 16.68× | 48.30× | 2.00 / 2.72 |
| TT-seq · mature + nascent · PE | 112.85 / 343.07 | 9.34 / 97.17 | 3.04× | 10.40× | 8.86 / 16.09 |
| TT-seq · mature + nascent · SE | 69.45 / 344.16 | 6.43 / 96.04 | 4.96× | 14.94× | 9.70 / 16.00 |
| PBMC · FASTQ to matrix | 142.46 / 940.30 | 29.73 / 182.37 | 6.60× | 6.13× | 2.03 / 2.59 |

Counts for each transcript group (EC) match in every ordinary bulk condition. Full PBMC BUS
counts and corrected gene/UMI matrices also match exactly. Abundance estimates can still
differ because of fragment sampling and statistical models. Matching output does not establish
biological accuracy. Timings depend on the workload, hardware and build settings.

The [full original-kallisto comparison](docs/kallisto-comparison-results.md) includes all
datasets, simulation accuracy, bootstrap modes, individual timings, CPU/RSS and numerical
agreement. Completed [sequence-bias results](docs/kallisto-comparison-results.md#completed-sequence-bias-observations)
have their own section because the abundance estimates differ materially; their timing ratios
are excluded from the table above. See the [benchmark guide](docs/benchmarks.md) for preparation
and methodology, and the [0.10.0 notes](docs/releases/0.10.0.md) for release changes.

## Index construction

Direct comparison of completed index construction on the same Apple Silicon machine,
using the same transcript target sets and eight requested threads. **Build-time ratio = tool
time / kallistors time**; for example, 4× means kallistors built the index four times faster.
Every successful entry is the median of three builds after one warmup.

| Reference | Tool | Build time, s | Build-time ratio | Peak RSS, GiB | Index size, GiB |
| --- | --- | ---: | ---: | ---: | ---: |
| GENCODE v50 | kallistors 0.8.1, with lookup tables | 12.72 | 1.00× | 4.97 | 1.23 + 1.14 |
| GENCODE v50 | kallistors 0.8.1, `--no-tables` | 10.98 | 0.86× | 5.22 | 1.23 |
| GENCODE v50 | kallisto 0.52.0 | 121.49 | 9.55× | 7.69 | 1.19 |
| GENCODE v50 | Salmon 2.8.0 | 52.18 | 4.10× | 10.11 | 1.96 |
| GENCODE v50 | piscem 0.23.0 | 47.12 | 3.70× | 5.14 | 0.57 |
| GENCODE v50 | Fulgor 4.2.0 | 46.28 | 3.64× | 14.15 | 0.35 |
| GENCODE v50 | Themisto 3.2.2 | 201.08 | 15.81× | 8.97 | 0.48 |
| Mature + nascent | kallistors 0.8.1, with lookup tables | 125.31 | 1.00× | 18.80 | 5.94 + 8.34 |
| Mature + nascent | kallistors 0.8.1, `--no-tables` | 98.30 | 0.78× | 18.78 | 5.94 |
| Mature + nascent | kallisto 0.52.0 | 907.84 | 7.24× | 20.15 | 6.13 |
| Mature + nascent | Salmon 2.8.0 | 255.78 | 2.04× | 15.42 | 5.31 |
| Mature + nascent | piscem 0.23.0 | 240.47 | 1.92× | 11.94 | 3.08 |
| Mature + nascent | Fulgor 4.2.0 | Unavailable | — | — | — |
| Mature + nascent | Themisto 3.2.2 | 1504.83 | 12.01× | 12.37 | 3.23 |

The lookup tables add disk space and speed up `quant` and `bus`. The other tools were measured with
kallistors 0.6.0. Times exclude downloads, reference preparation and tool compilation; index sizes cover the
saved indexes. All completed runs are retained, including background-activity flags.
Fulgor's nascent build failed.
See the [original build details](docs/kallisto-comparison-results.md#index-construction),
[Salmon/piscem build details](docs/salmon-piscem-results.md#index-construction), and
[Fulgor/Themisto setup details](docs/mapping-comparison-results.md#setup-at-eight-requested-threads).

## Compatibility notes

- **Indexes:** build and load kallisto v13-compatible transcriptome indexes; amino-acid
  BUS indexes are also supported.
- **Quantification:** paired-end estimates fragment lengths from reads; single-end requires
  a mean and standard deviation. Optional sequence-bias correction requires the transcript FASTA.
- **Outputs:** kallisto-style abundance files, bootstrap samples and supported BUS/BAM workflows.
  Abundance estimates and bootstrap values can differ from original kallisto.
- **Limits:** general long-read quantification and fusion detection are not implemented.
  Long-read filtering is available for BUS workflows.

See [compatibility details](docs/compatibility.md) for supported options and output differences,
and the [numerical comparisons](docs/kallisto-comparison-results.md#native-abundance-agreement)
for measured agreement with original kallisto.

## Usage

### As a Binary

Download [prebuilt binaries](https://github.com/deminden/kallistors/releases) for Linux x86_64,
macOS x86_64/arm64 or Windows x86_64. Releases include SHA-256 checksums. To install from source,
use Rust 1.97 or newer:

```bash
cargo install --locked --git https://github.com/deminden/kallistors kallistors
```

Common commands:

```bash
# Build a transcriptome index and its lookup tables
kallistors index -i transcripts.idx -t 8 transcripts.fa.gz

# Quantify paired-end reads
kallistors quant -i transcripts.idx -o paired_out -t 8 reads_1.fq.gz reads_2.fq.gz

# Quantify single-end reads: supply fragment mean and standard deviation in bases
kallistors quant -i transcripts.idx -o single_out -t 8 \
    --single -l 200 -s 20 reads.fq.gz

# Quantify multiple samples with one index load
kallistors quant -i transcripts.idx -o results -t 8 --batch samples.tsv

# Keep the class counts, and quantify from them later without the reads
kallistors quant -i transcripts.idx -o counts -t 8 --save-classes reads_1.fq.gz reads_2.fq.gz
kallistors quant -i transcripts.idx -o again -t 8 -b 100 --from-classes counts/classes.kec

# Mature plus nascent RNA: give both FASTA files, then quantify as above
kallistors index -i nac.idx -t 8 mature.fa.gz nascent.fa.gz

# Generate BUS output for 10x Genomics v3
kallistors bus -i transcripts.idx -o bus_out -t 8 -x 10XV3 reads_1.fq.gz reads_2.fq.gz
```

- Quantification writes `abundance.tsv`, `run_info.json` and `abundance.h5` by default.
  Use `--plaintext` to omit HDF5 output.
- A batch manifest is a headerless TSV with a sample ID and two FASTQ paths per row
  for paired-end input, or one path with `--single`. Results go to `results/<sample-id>/`.
  See the [batch manifest format](docs/usage.md#quantify-a-batch-of-samples).
- `index` also writes `transcripts.idx.tables`, which `quant` and `bus` load to run faster. Keep it beside the
  index. For an existing index, run `kallistors index-tables -i transcripts.idx -t 8` once.
- `quant --classic` reproduces the engine of version 0.7. The default engine finds the same equivalence
  classes; estimated counts differed by at most 1.5e-8 reads. See
  [the two engines](docs/usage.md#default-and-classic-engine).
- Add `-b 100 --seed 42` to generate 100 bootstrap samples. `quant` with 50 is 17 to 36 times as fast as in 0.9.2 on GENCODE; see the
  [measurements](docs/releases/0.10.0.md#measurements).
- Enable sequence-bias correction with `--bias --transcripts transcripts.fa.gz`.
- Bulk mapping chooses its cache size automatically. Override it with, for example,
  `--match-cache-size 4GiB`; see [memory settings](docs/match-cache.md).
- BUS output needs downstream processing to produce a gene-count matrix; see the
  [complete single-cell workflow](docs/benchmarks.md#single-cell-complete-10x-pbmc-1k-v3).

The [command-line guide](docs/usage.md) covers additional BUS technologies, BAM input/output,
batch input, amino-acid indexes, long-read BUS filtering and output options.

### As a Crate

Use kallistors from Rust to build indexes, map reads and estimate transcript abundance.
Add to `Cargo.toml`:

```toml
[dependencies]
kallistors = { git = "https://github.com/deminden/kallistors" }
```

See [Rust examples and configuration](docs/development.md#using-the-rust-library) for index
construction, paired-end quantification, counts for both library orientations, threading and fragment
sampling.

## Documentation

- [Command-line guide](docs/usage.md), [class files](docs/class-files.md) and [compatibility details](docs/compatibility.md).
- [Benchmark methodology](docs/benchmarks.md) and full results for
  [Salmon/piscem](docs/salmon-piscem-results.md), [original kallisto](docs/kallisto-comparison-results.md)
  and [mapping-only tools](docs/mapping-comparison-results.md).
- [Development guide](docs/development.md): Rust API examples, testing, debugging and source layout.
- [Release notes](docs/releases/0.11.0.md).

## Contributing

Open an issue to discuss ideas, report bugs, or request features.

Pull requests are encouraged, especially for:

- performance improvements
- correctness / numerical stability fixes
- additional tests (including cross-validation vs original)
- documentation, examples, and benchmarking

Development workflow notes are in [docs/development.md](docs/development.md).

## License

This project is licensed under the MIT License. See `LICENSE`.
