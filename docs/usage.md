# Command-line guide

Start with the [README quick start](../README.md#as-a-binary) for installation, index
construction, paired/single-end quantification and standard 10x BUS output. This guide
covers additional options and protocols. Use `kallistors <command> --help` for the full
option list, and check the [compatibility guide](compatibility.md) for supported combinations.

## Quantification options

`quant -t N` sets the thread count for mapping and abundance inference. Paired-end
quantification estimates fragment lengths from the reads. Single-end quantification
requires the fragment mean (`-l`) and standard deviation (`-s`) in bases. The paired
histogram determines transcript-specific conditional means and effective lengths;
single-end uses a Gaussian model. See [fragment sampling](fragment_length_sampling.md).

Quantification writes `abundance.tsv`, `run_info.json` and, by default, `abundance.h5`
in the output directory. Field names and HDF5 structure follow kallisto conventions.
Use `--plaintext` to omit HDF5 output and write any bootstrap results as TSV files.

Paired-end results depend slightly on the thread count, through the sample of fragment lengths. If runs with different thread
counts have to agree, give all of them the same `--fragment-length-threads N`; `run_info.json` records the sample. See
[fragment sampling](fragment_length_sampling.md#configuration).

### Keep the class counts

With `--save-classes`, `quant` also writes `classes.kec`, and with `--classes-only` nothing else. It is a small file (0.7 to 3 MB for most human libraries) from which the
sample can be quantified again without its reads, for example with more bootstrap samples. Many samples can be merged into one file. See
[class files](class-files.md).

### Quantify a batch of samples

`quant --batch` loads and prepares the index once, then quantifies each sample in manifest
order. Use a headerless, tab-separated file with one sample per row:

```text
sample-a	sample-a_R1.fq.gz	sample-a_R2.fq.gz
sample-b	sample-b_R1.fq.gz	sample-b_R2.fq.gz
```

```bash
kallistors quant -i transcripts.idx -o results -t 8 --batch samples.tsv
```

Paths are relative to the manifest directory unless absolute. Blank lines and lines
starting with `#` are ignored. IDs must be unique regardless of case, start with an
ASCII letter or digit, and use only ASCII letters, digits, dots, underscores or hyphens.
Trailing dots and Windows device names are reserved. Each sample writes its usual
outputs under `results/<sample-id>/`. A sample error stops the batch and leaves completed
samples in place.

All samples share CLI options. For single-end batches, use one FASTQ column per row and
pass `--single -l MEAN -s SD`. Paired batches estimate fragment lengths independently
for each sample. The index stays in memory during quantification and output.

### Strand selection

Bulk quantification is unstranded by default. Choose the library's orientation with
`--fr-stranded` (first mate in transcript orientation) or `--rf-stranded` (first mate in
reverse-complement orientation). Paired libraries require the opposite orientation for
the second mate. For example, quantify a reverse-stranded paired library with:

```bash
kallistors quant -i transcripts.idx -o counts -t 8 --rf-stranded \
    reads_1.fq.gz reads_2.fq.gz
```

The same strand flags apply to single-end reads together with `--single -l MEAN -s SD`.
Choose only one strand flag; omit both for an unstranded library.

If the strand is not known yet, `--save-classes --all-strands` keeps the counts for all three choices, to
[choose one later](class-files.md#strands). Rust programs can get the counts of both orientations
[in one mapping pass](development.md#count-both-library-orientations-in-one-pass).

### Default and classic engine

Version 0.8 has a new default engine for `quant`. It applies the same mapping rules and runs
the same EM rounds as earlier versions, in less time and memory. Two of its steps are not
bit-for-bit those of earlier versions:

- **EM arithmetic.** Sums are taken in another order. In validation, estimated counts differed
  from the classic engine by at most 1.5e-8 reads.
- **Repeated reads.** A read whose bases repeat an earlier read is counted like that one. Reads
  are compared by 64 bits of a hash, so two different reads are mistaken for each other with a
  probability of 2<sup>-63</sup> per comparison. This needs more than one thread.

Equivalence classes and their counts were identical in every validated library.

`quant --classic` runs the engine of version 0.7 instead, for example to continue a study with
the numbers of earlier runs. With one thread (`-t 1`) they are the same to the last digit; with more,
the last digits vary from run to run, as they did in 0.7. `--bias` is only available there
and selects it by itself; `quant` reports that.

### Lookup tables beside an index

Most of the time to load an index goes into tables that are the same every time. `kallistors
index` therefore stores them beside the index, as `transcripts.idx.tables`, and `quant` and `bus` load
them. They need about as much space as the index (1.2 GB for GENCODE v50, 9 GB for human mature plus
nascent RNA) and do not change results. The index itself has the format of kallisto and does not depend on them.

- Skip them with `kallistors index --no-tables`, for example if disk space matters more.
- Add them to an index from kallisto or an earlier version:

  ```bash
  kallistors index-tables -i transcripts.idx -t 8
  ```

- Keep the two files together when you move or copy an index. Without the tables, `quant` and
  `bus` work as well, but more slowly, and say how to add them.
- If the index was replaced, `quant` and `bus` report that the old tables do not belong to it and ignore
  them. Run `index-tables` again.
- If they cannot be written, for example because the disk is full, `index` warns and leaves a complete
  index.

`bus` uses them for technologies with barcode, UMI and one cDNA read in FASTQ files, such as 10x. BAM input,
paired cDNA reads, tag sequences and long reads load the index as before.

Some indexes have no tables, and are loaded as before: those with more than 2.1 billion k-mers, amino-acid
indexes, indexes with a k-mer size other than 31 and those with shades.

### Mature plus nascent RNA

A reference with introns or whole pre-mRNAs needs no other options. Give all FASTA files to `index` and use the
index with `quant` or `bus` as usual:

```bash
kallistors index -i nac.idx -t 8 mature.fa.gz nascent.fa.gz
kallistors quant -i nac.idx -o out -t 8 reads_1.fq.gz reads_2.fq.gz
```

Only the resources grow with the reference. For the human mature-plus-nascent reference (1.6 billion k-mers), the
index and its tables take 15 GB of disk space, building them up to 19 GiB of memory and `quant` 9 to 10 GiB, against
2.6 GB, 5 GiB and 2 GiB for GENCODE v50. See the [measurements](releases/0.8.1.md#from-transcriptome-to-nascent-rna) for
references in between.

### Bootstrap samples

Use `-b/--bootstrap-samples` to request bootstrap samples and `--seed` to select the seed:

```bash
kallistors quant \
    -i path/to/index.idx \
    -o out_dir \
    -t 8 \
    -b 100 \
    --seed 42 \
    reads_1.fq reads_2.fq
```

HDF5 stores bootstrap count vectors under `/bootstrap/bs*`; `--plaintext` writes
`bs_abundance_*.tsv`. The HDF5 layout is compatible with original kallisto and works with sleuth and with edgeR's
`catchKallisto`, but bootstrap values differ.

A sample depends on the seed and its number only: the first 20 of `-b 100` are those of `-b 20`.

`--bootstrap-matrix` writes all samples as one matrix instead of one vector for each. It has the expressed transcripts only and
rounds to single precision, with a relative error below 1e-5. For 100 samples of an airway library, `abundance.h5` takes 64 MB instead
of 150 MB. **Programs for kallisto output do not know this layout**, so it is not the default. In Python:

```python
import h5py, numpy as np
with h5py.File("abundance.h5") as f:
    rows = f["bootstrap_matrix/transcripts"][:]         # places of the rows in aux/ids and est_counts
    draws = f["bootstrap_matrix/est_counts"][:]         # one row per transcript, one column per sample
    all_draws = np.zeros((f["est_counts"].size, draws.shape[1]), np.float32)
    all_draws[rows] = draws                             # the other transcripts are zero in all samples
```

Every sample resamples the reads and starts the EM from a random point. Transcripts that the reads cannot tell apart therefore
vary strongly between samples. Fifty samples add 1 to 15 seconds for human libraries at 8 threads (Apple M5). See the
[0.10.0 notes](releases/0.10.0.md) for the method, measurements and simulations. `--classic` computes samples as versions
before 0.10 did, from equal abundances and in double precision, which takes much longer. See [output compatibility](compatibility.md#output).

### Sequence-bias correction

Enable sequence-specific bias correction with `--bias --transcripts transcripts.fa.gz`.
The transcript FASTA is required. The [completed bias comparison](kallisto-comparison-results.md#completed-sequence-bias-observations)
reports the observed differences from original kallisto.

## Mapping without abundance inference

`pseudoalign` writes counted equivalence classes (ECs): groups of transcripts compatible
with a read or paired fragment. It skips abundance inference and uses a TSV file as its
output, rather than a quantification directory:

```bash
kallistors pseudoalign --index transcripts.idx \
    --reads reads_1.fq.gz --reads2 reads_2.fq.gz \
    --threads 8 --out ec_counts.tsv
```

Omit `--reads2` for single-end mapping. The TSV columns are `ec_id`, `count` and
`transcripts`; the last column contains comma-separated, zero-based transcript IDs from
the index. EC numbers can change with processing order, so compare complete transcript
sets and their counts rather than row numbers. This is aggregated mapping output, not a
per-read alignment file.

For single-end EC comparisons with `quant`, also supply the same fragment mean using
`--fragment-length MEAN`, and match any strand or `--single-overhang` options. Without
that mean, `pseudoalign` does not apply the single-end fragment-length filter.

## Index options

`kallistors index` defaults to `k = 31` and one thread. When `-m/--min-size` is omitted,
it selects a kallisto-compatible minimizer length. Pass `-t N` to set the build thread
count and `--timings` to print timing information. Supply plain or gzip-compressed FASTA
files in input order. A `.gz` file can contain multiple concatenated gzip members.
Repeated transcript names are rejected by default; `--make-unique`
appends numeric suffixes to make them distinct. Keep those renamed identifiers consistent
with downstream annotations.

Inspect an existing index's version, k-mer/minimizer lengths and transcript/graph counts with:

```bash
kallistors index-info --index transcripts.idx
```

This reads metadata; mapping compatibility requires a separate mapping check. The default
builder input is nucleotide transcript FASTA; `--aa` builds an amino-acid BUS index from
protein FASTA:

```bash
kallistors index \
    -i proteins.idx \
    --aa \
    proteins.fa.gz
```

## Single-cell protocols

The `-x` technology setting describes barcode, UMI and cDNA locations. List the supported
presets without supplying an index or reads:

```bash
kallistors bus --list
```

The README shows standard `10XV3` input. For a complete FASTQ-to-matrix workflow, see the
[PBMC benchmark recipe](benchmarks.md#single-cell-complete-10x-pbmc-1k-v3).

### Strand selection

Nucleotide BUS defaults to unstranded processing. Choose a strand flag from the library
protocol; the technology preset alone does not infer strandedness. For example, retain
10x v3 cDNA reads in transcript orientation with:

```bash
kallistors bus -i path/to/index.idx -o bus_fw -x 10XV3 --fr-stranded reads_1.fq reads_2.fq
```

### Amino-acid BUS mapping

Translate cDNA reads against the protein index built with `index --aa`:

```bash
kallistors bus \
    -i proteins.idx \
    -o bus_out \
    -x 10XV3 \
    --aa \
    reads_1.fq reads_2.fq
```

Amino-acid mode supports single-cDNA technologies and reports `n_frame_clashes` in
`run_info.json`. Paired BUS technologies are rejected in this mode.

### Transcriptome and genome BAM output

These output modes are supported by `bus`; `quant --pseudobam` and `quant --genomebam`
currently return an unsupported-feature error.

Write transcriptome pseudobam output for supported single-cDNA or paired technologies:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV3 \
    --pseudobam \
    reads_1.fq reads_2.fq
```

Project placements to genome coordinates and write a BAI or CSI index. Supply matching
GTF annotations and chromosome lengths:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o genome_bus_out \
    -x 10XV3 \
    --genomebam \
    --gtf annotations.gtf \
    --chromosomes chromosomes.txt \
    reads_1.fq reads_2.fq
```

Unpaired multi-sequence custom technologies are rejected for BAM output and strand-specific
processing. See [BUS compatibility](compatibility.md#bus).

### Custom technology and UMI tags

Custom technology triples can extract an RX UMI from FASTQ comments:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 0,0,16:RX:1,0,0 \
    reads_1.fq reads_2.fq
```

### Batch and interleaved input

A batch file lists a sample ID followed by the FASTQ files for that sample:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV3 \
    -B samples.tsv \
    --batch-barcodes
```

Interleaved FASTQ input uses kallisto's `--inleaved` spelling:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV3 \
    --inleaved \
    interleaved.fq
```

### SmartSeq3

SmartSeq3 uses kallisto's default UMI tag sequence; override it with `-T` when needed:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x SMARTSEQ3 \
    -T ATTGCGCAATG \
    sample_bc1.fq sample_bc2.fq reads_1.fq reads_2.fq
```

### BAM input

Read barcode tags CR/CB and UMI tags UR/RX from BAM input:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV2 \
    --bam \
    alignments.bam
```

### Unmapped-read diagnostics and long reads

Write per-read unmapped k-mer ratios alongside BUS output:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV3 \
    --unmapped \
    reads_1.fq reads_2.fq
```

Long-read BUS mode filters reads above the unmapped k-mer threshold:

```bash
kallistors bus \
    -i path/to/index.idx \
    -o bus_out \
    -x 10XV3 \
    --long \
    --platform ONT \
    --error-rate 0.01 \
    --threshold 0.8 \
    --unmapped \
    reads_1.fq reads_2.fq
```

General long-read quantification is not implemented; these options apply to BUS processing.

## Match-cache memory

Bulk `quant` and `pseudoalign` accept `--match-cache-size auto` (the default) or an
aggregate budget such as `256MiB` or `4GiB`. Automatic budgets scale with the number of
mapping workers. See [match-cache sizing](match-cache.md) for defaults, rounding and
memory accounting.
