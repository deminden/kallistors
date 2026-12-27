Indexes of random transcripts, written by kallisto 0.52.0 with records of 8 bytes (its own release) and of 16 bytes
(Bioconda's build, compiled for k-mers up to 63), with simulated reads and the abundances from kallisto, which are the
same for both.

- `plain`: 5 transcripts whose graph has no unitigs of one k-mer, so that no k-mer shows the width.
- `repeats`: transcripts with shared repeats and a D-list, with one-k-mer unitigs, abundant k-mers and frequent minimizers.

Files end in `.fixture`: `NAME.8` and `NAME.16` are the indexes, `NAME_1.reads` and `NAME_2.reads` gzipped FASTQ files, and
`NAME.abundance` is `abundance.tsv`.
