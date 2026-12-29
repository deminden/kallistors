# Compatibility

kallistors supports kallisto v13 indexes, paired/single-end quantification and the BUS modes
described below. See the [README](../README.md#quick-start) for common commands and the
[command-line guide](usage.md) for additional examples. Unlisted kallisto options require
separate compatibility checks.

## Quantification

- Complete EC parity means identical counts for each transcript set, independent of EC numbering.
  Equal `run_info.json` totals alone do not establish EC parity.
- Both scanners resume ordinary lookup after one recovery probe following a failed jump.
  The probe waits for the next valid k-mer across invalid bases, preserving later conflicting
  hits used to reject incompatible mappings.
- `--fr-stranded` and `--rf-stranded` retain strand annotations. A mapped mate rejected by
  strand rejects the pair; a genuinely unmapped mate can still allow its matching partner.
- The library functions that count [both orientations in one pass](development.md#count-both-library-orientations-in-one-pass)
  give the classes of one run without a strand flag and one run with each. Original kallisto has no such mode.
- Paired effective lengths use the empirical fragment histogram. The default
  [sampling policy](fragment_length_sampling.md) follows original kallisto's 10,000-observation
  goal and 8 MiB sequence buffers. With several threads the sample can exceed the goal; it is
  fixed for a given input and thread count, whereas original kallisto's depends on worker timing.
  `--fragment-length-threads` fixes it for all thread counts.
- Single-end quantification requires a fragment mean and standard deviation (`-l` and `-s`).
- Different fragment models can change effective lengths, EM convergence and ambiguous isoform
  estimates even when EC counts match. Matching upstream behavior establishes compatibility;
  biological accuracy requires independent evidence.
- Sequence-specific bias correction is supported with `--bias --transcripts FASTA`.
  General real-data abundance parity with upstream bias correction is not established.
- Bootstrap HDF5 layout is compatible. Bootstrap RNG and sample values can differ from upstream.
- BAM output is supported by `bus`. The `quant --pseudobam` and `quant --genomebam` flags
  are recognized but return an unsupported-feature error.
- General long-read quantification and fusion detection are not implemented.

- `quant` has a default and a classic engine with the same mapping rules and EM rounds. See
  [their differences](usage.md#default-and-classic-engine).

## Indexes

The Rust builder supports nucleotide transcript FASTA and amino-acid BUS indexes (`index --aa`).
It is checked against standard upstream builds using `MAX_KMER_SIZE=32`.
Distinguish mode and genomic D-list construction are outside its supported surface. It always writes k-mer records of
8 bytes, which kallisto's own releases read but Bioconda's builds of 0.51.1 and 0.52.0 do not.
Indexes that kallisto built with a D-list can be used for
mapping and quantification. See [index format](index_format_notes.md) for layout and
platform assumptions. Format-compatible indexes need not be byte-identical.

Indexes from kallisto builds with k-mer records of 8 bytes and of 16 bytes can be used if `k` is at most 31. The second kind
comes from Bioconda's kallisto 0.51.1 and 0.52.0, which are compiled for k-mers of up to 63. `kallistors index-info`
prints the size as `kmer_record_bytes`. Larger records are refused.

**kallistors 0.9.0 and earlier misread indexes with 16-byte records.** Most made it stop with an error or a crash. If the
graph has no unitigs of a single k-mer, no abundant k-mers and no D-list, which happens with small sets of transcripts, it
finished with wrong counts. Results from such an index should be computed again.

## BUS

Supported features include fixed presets and custom technology triples, batch/interleaved FASTQ,
BAM input tags, SmartSeq3 tags, long-read BUS filtering, amino-acid BUS mapping and transcriptome
or genome BAM output.

Nucleotide BUS defaults to unstranded processing. `--fr-stranded` retains cDNA reads
in transcript orientation; `--rf-stranded` retains reverse-complement cDNA reads.
For paired technologies these require opposite orientations for the second mate.
Explicit strand flags load transcript orientation annotations for FASTQ and BAM
input; annotations are read from existing v13 indexes without rebuilding them.
Choose the flag from the library protocol; the technology preset alone does not
infer strandedness. Ordinary stranded and unstranded counting use packed graph
storage while preserving the annotations needed by their filters.

Ordinary FASTQ BUS counting uses ordered parallel mapping for single-cDNA,
compound-barcode, synthetic-barcode, tagged and paired layouts. Ordinary BAM
input is decoded in bounded batches for the same counting workers. Read limits,
ambiguity flags, raw/corrected tag precedence and output order are preserved.
Paired BUS records every qualifying fragment length, independently of the
sampling quota used for bulk fragment estimation. Modes requesting long-read
filtering, amino-acid mapping, unmapped-read diagnostics or BAM output retain
the metadata required by those features.

Amino-acid mode supports single-cDNA technologies and rejects paired BUS technologies.
Unpaired multi-sequence custom technologies are rejected for BAM output and strand-specific
processing. Genome BAM output requires matching GTF annotations and chromosome lengths.

## Output

Quantification writes `abundance.tsv` and `run_info.json`; HDF5 is enabled by default.
`--plaintext` writes bootstrap TSVs instead of HDF5. `--bootstrap-matrix` writes bootstrap samples in
[a smaller layout](bootstraps.md#compact-matrix) that kallisto and sleuth do not have. `run_info.json` has fields that kallisto's does
not have, among them `match_cache` and `fragment_lengths`. [Class files](class-files.md) are a format of kallistors. HDF5 uses DEFLATE level 1 and chunks
bounded to 16,384 elements. Dataset schemas and values can be checked independently with
`scripts/check_hdf5_output.py` using native HDF5 through h5py.

Bootstrap samples start from random points and stop separately for each group of connected transcripts, unlike those of
kallisto, which start from equal abundances. `quant --classic` keeps kallisto's rules. For the same counts of
equivalence classes, seed and effective lengths, samples are the same with any number of threads. Paired-end runs with
different numbers of threads can sample other fragment lengths, which changes effective lengths and thus the values
slightly; `--fragment-length-threads` avoids this. Samples differ between quantifiers, between versions before and after 0.10, and
slightly between 0.10 and 0.11: since 0.11 a sample does not depend on how many are requested.
