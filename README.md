# kallistors

[![crates.io](https://img.shields.io/crates/v/kallistors.svg)](https://crates.io/crates/kallistors)
[![CI](https://github.com/deminden/kallistors/actions/workflows/ci.yml/badge.svg)](https://github.com/deminden/kallistors/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Fast RNA-seq quantification in Rust. kallistors maps reads to a transcriptome by pseudoalignment and estimates transcript
abundances as [kallisto](https://github.com/pachterlab/kallisto) does. It reads and writes the same indexes and output files, and
adds small files from which samples can be quantified again without their reads.

- **Fast:** 21 to 56 times as fast as kallisto 0.52.0 and 8 to 23 times as fast as Salmon and piscem on human bulk libraries with
  8 threads. 22 million read pairs take 6 seconds on an Apple M5. [Performance](#performance)
- **Bootstraps in seconds:** a muscle library with 30 bootstrap samples takes 2.7 s instead of 304 s with kallisto.
- **Reads needed once:** a [class file](docs/class-files.md) of about 3 MB replaces the reads of a sample for quantification. Thousands of samples can
  share one file.
- **Large references:** the same commands work for mature plus nascent RNA, 10 to 15 times as fast as kallisto.
- **Single-cell:** BUS files for 10x Genomics and other technologies, from FASTQ or BAM.
- **Compatible:** kallisto v13 indexes, `abundance.tsv`, `abundance.h5` and `run_info.json`. It works with the tools that read
  kallisto output, such as sleuth, tximport and edgeR.

[Install](#install) · [Quick start](#quick-start) · [Common tasks](#common-tasks) · [Performance](#performance) ·
[Rust library](#rust-library) · [Documentation](#documentation)

## Install

```bash
cargo install kallistors --locked
```

This needs Rust 1.97 or newer. [Prebuilt binaries](https://github.com/deminden/kallistors/releases) for Linux x86_64, macOS x86_64/arm64
and Windows x86_64 come with SHA-256 checksums.

## Quick start

```bash
# Once for each transcriptome: build the index
kallistors index -i transcripts.idx -t 8 transcripts.fa.gz

# Paired-end reads
kallistors quant -i transcripts.idx -o sample1 -t 8 reads_1.fq.gz reads_2.fq.gz

# Single-end reads: also give the mean and standard deviation of the fragment lengths
kallistors quant -i transcripts.idx -o sample2 -t 8 --single -l 200 -s 20 reads.fq.gz
```

`quant` writes to the directory given with `-o`:

| File | Content |
| --- | --- |
| `abundance.tsv` | Length, effective length, estimated counts and TPM of each transcript |
| `abundance.h5` | The same in HDF5, with bootstrap samples. `--plaintext` writes text files instead |
| `run_info.json` | Numbers of reads, mapping rate, fragment lengths, version and command |
| `classes.kec` | Only with `--save-classes` or `--classes-only`: the [class file](docs/class-files.md) |

`index` also writes `transcripts.idx.tables`, which lets `quant` and `bus` start faster. Keep it beside the index. For an index
that has none, such as one from kallisto, run `kallistors index-tables -i transcripts.idx -t 8` once.

## Common tasks

### Stranded libraries

Add `--rf-stranded` (most dUTP kits) or `--fr-stranded`. Without them, reads of both strands count.
[More](docs/usage.md#strand-selection)

### Many samples

A tab-separated file has a sample ID and its FASTQ files in each line. The index is loaded once, and results go to
`results/<sample ID>/`. [More](docs/usage.md#quantify-a-batch-of-samples)

```bash
kallistors quant -i transcripts.idx -o results -t 8 --batch samples.tsv
```

### Bootstrap samples

Bootstrap samples show how uncertain estimates are, for example between similar isoforms. Tools for differential expression of
transcripts use them. [More](docs/bootstraps.md)

```bash
kallistors quant -i transcripts.idx -o sample1 -t 8 -b 100 reads_1.fq.gz reads_2.fq.gz
```

`--bootstrap-matrix` stores them in less than half of the space, for your own scripts.

### Keep samples without their reads

A class file has all that quantification needs from the reads. From it, `quant` computes the same abundances and bootstrap
samples, without mapping again:

```bash
# Map once. --save-classes instead of --classes-only also writes the usual results.
kallistors quant -i transcripts.idx -o counts/s1 -t 8 --classes-only s1_1.fq.gz s1_2.fq.gz

# Put all samples into one file, and quantify them whenever needed
kallistors classes merge -i transcripts.idx -o study.kec -t 8 counts
kallistors quant --from-classes study.kec -o results -t 8 -b 100
```

The [guide to class files](docs/class-files.md) covers strands that are not known yet, archives of thousands of samples, adding samples later and
use on clusters.

### The same results on every machine

Paired-end results depend slightly on the number of threads, as in kallisto. Add `--fragment-length-threads 4` to all runs of a project to
get identical results with any `-t`. [Why, and how much it matters](docs/fragment_length_sampling.md)

### Nascent RNA

Build the index from both FASTA files. All other commands stay the same. [Requirements](docs/usage.md#mature-plus-nascent-rna)

```bash
kallistors index -i nac.idx -t 8 mature.fa.gz nascent.fa.gz
```

### Single-cell data

```bash
kallistors bus -i transcripts.idx -o bus_out -t 8 -x 10XV3 reads_1.fq.gz reads_2.fq.gz
```

[bustools](https://bustools.github.io) turns the BUS file into a gene-count matrix; see the
[complete workflow](docs/benchmarks.md#single-cell-complete-10x-pbmc-1k-v3) and [other technologies](docs/usage.md#single-cell-protocols).

### More options

- `--bias --transcripts transcripts.fa.gz` corrects for sequence bias.
- `pseudoalign` writes the counts of equivalence classes as text, without abundances.
- `--match-cache-size` sets the memory for [repeated matches](docs/match-cache.md). The default fits the thread count.
- `quant --classic` runs the engine of version 0.7, for [comparisons](docs/usage.md#default-and-classic-engine).

## Performance

Whole commands on an Apple M5 with 8 threads, loading and output included; medians of three runs. All tools had the same reads and
transcripts.

| Library and reference | kallistors | kallisto 0.52.0 | Speedup |
| --- | ---: | ---: | ---: |
| Muscle, paired-end | 1.94 s | 41.3 s | **21×** |
| Muscle, single-end | 1.29 s | 49.1 s | **38×** |
| Muscle, paired-end, 30 bootstrap samples | 2.67 s | 303.7 s | **114×** |
| Airway, paired-end | 5.82 s | 165.9 s | **29×** |
| Airway, single-end | 4.00 s | 223.4 s | **56×** |
| Fibroblast, paired-end | 8.53 s | 189.8 s | **22×** |
| Mature plus nascent RNA, TT-seq, paired-end | 9.34 s | 97.2 s | **10×** |
| 10x PBMC, FASTQ to matrix | 29.7 s | 182.4 s | **6×** |
| Index of GENCODE v50, with lookup tables | 12.7 s | 121.5 s | **10×** |

| Compared with, on GENCODE v50 | Paired-end | Single-end |
| --- | ---: | ---: |
| Salmon 2.8.0, sketch mode | 7.9–9.7× | 7.9–8.9× |
| Salmon 2.8.0, selective alignment | 19–21× | 20–23× |
| piscem 0.23.0 + piscem-infer 0.7.0 | 10–12× | 13–15× |

`quant` needs about 2 GB of memory with GENCODE v50, less than kallisto and more than piscem, and 9 to 10 GB with mature plus nascent RNA. The numbers are
from kallistors 0.8.1, those with bootstraps from 0.10.0; later versions give the same abundances at the same speed. Tools differ in
how they map and estimate, so that their results are not the same.

[All measurements](docs/performance.md) have times on one thread, memory, versions and index construction with all tools.

## Agreement with kallisto

The counts of all equivalence classes were identical to those of kallisto in every bulk library tested, and so were single-cell matrices. Estimated
abundances can differ slightly, because kallisto samples fragment lengths in an order that changes between runs. Bootstrap samples
[start from random points](docs/bootstraps.md#how-samples-are-computed) and have other values. Long-read quantification and fusion detection are not
implemented. See [compatibility](docs/compatibility.md) and the
[numerical comparison](docs/kallisto-comparison-results.md#native-abundance-agreement).

## Rust library

```toml
[dependencies]
kallistors = "0.11.0"
```

The library builds and loads indexes, maps reads on your threads or its own, counts both library orientations in one pass, estimates abundances and
reads and writes class files. See the [examples](docs/development.md#using-the-rust-library).

## Documentation

| Guide | Content |
| --- | --- |
| [Command line](docs/usage.md) | All commands and options with examples |
| [Class files](docs/class-files.md) | Keep, merge and quantify samples without reads |
| [Bootstrap samples](docs/bootstraps.md) | Use, storage and reading them in Python and R |
| [Fragment lengths](docs/fragment_length_sampling.md) | How they are sampled, and equal results with any thread count |
| [Compatibility](docs/compatibility.md) | Differences from kallisto |
| [Performance](docs/performance.md) and [benchmarks](docs/benchmarks.md) | Measurements and how to repeat them |
| [Development](docs/development.md) | Rust examples, tests and source layout |
| [Release notes](docs/releases/0.11.0.md) and [changelog](CHANGELOG.md) | What changed |

## Contributing

Issues with ideas, bugs and questions are welcome, and so are pull requests, especially for performance, numerical correctness, tests and
documentation. See the [development notes](docs/development.md).

## License

MIT, see [LICENSE](LICENSE).
