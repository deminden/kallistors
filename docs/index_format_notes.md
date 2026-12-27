# kallisto v13 index format

Source files in original kallisto v0.52.0:

- `src/KmerIndex.cpp`
- `src/KmerIndex.h`
- `ext/bifrost/src/IO.tcc`
- `ext/bifrost/src/Kmer.hpp`

## High-level layout (index built via `kallisto index`)

The index is written in two stages:

1) `KmerIndex::BuildDeBruijnGraph(...)` writes the header + dBG + MPHFs.
2) `KmerIndex::write(std::ofstream&)` appends node data and transcript metadata.

Observed binary layout (little-endian on x86_64):

1. `size_t INDEX_VERSION`
2. `size_t dbg_size` (bytes for `dbg.writeBinary` output)
3. `dbg_size` bytes: `CompactedDBG::writeBinary` (graph + index)
4. `size_t mphf_size`
5. `mphf_size` bytes: boophf MPHFs (`mphf->save`)
6. `uint64_t dlist_size`
7. `uint64_t dlist_overhang`
8. `dlist_size` entries of `Kmer` (binary)
9. `size_t node_count`
10. For each node:
    - head k-mer string, length `k` bytes (ASCII)
    - `uint32_t node_size`
    - `node_size` bytes: serialized `Node`
11. `int num_trans`, plus `dlist_size` if the index has a D-list
12. `num_trans` x `int` transcript lengths
13. `num_trans` x (`size_t name_len` + `name_len` bytes) transcript names
14. `size_t onlist_size`
15. `onlist_size` bytes: Roaring bitmap (`onlist_sequences.write`)

## Extracting k-mer length

`CompactedDBG::readBinaryGraph` reads a small graph header:

- `size_t file_format_version`
- `int rk` (k-mer length)
- `int rg` (minimizer length)

This header is at the beginning of the `dbg_size` bytes.

## Kmer binary size

`Kmer` uses `MAX_KMER_SIZE` (default 32). Storage is `MAX_K/4` bytes, so:

- default `Kmer` binary size = 32/4 = 8 bytes

Bioconda compiles kallisto 0.51.1 and 0.52.0 with `MAX_KMER_SIZE=64`, for k-mers of up to 63 bases. Their records take
16 bytes, also for `k = 31`, with a second word of zeros. This concerns:

- unitigs of one k-mer and abundant k-mers in the graph;
- the minimizers listed at the end of the graph;
- the keys in the last level of the MPHF;
- the entries of the D-list;
- the hash of the MPHF, which covers all 16 bytes of a minimizer. The place of nearly every minimizer differs.

The order that selects minimizers is the same up to `MAX_KMER_SIZE=64`.

Index v13 does not record the width, but each of these parts only fits one:

- a marker word and a second copy of the three unitig counts follow the k-mers of the graph;
- the listed minimizers end where the graph does, and the last level of the MPHF where the MPHF does;
- the number of nodes, which the graph gives as well, follows the D-list.

All parts that have records must show the same width. Indexes from kallisto can lack
all of them if they have few transcripts, and those from kallistors often do, as it stores unitigs of one k-mer like
longer ones. Then the hash decides: with the right one every minimizer of the graph has a place in the
MPHF, and with the other about one in six has none. kallistors looks up as many as 4,096 minimizers. This check is made for
every index.

Records of 24 or 32 bytes, from builds for even longer k-mers, are recognized and refused.

## Notes / assumptions for kallistors

- We currently assume:
  - `size_t` = 8 bytes
  - little-endian host
  - `MAX_KMER_SIZE` = 32 or 64 (8- or 16-byte `Kmer`) and `k <= 31`
- The supported builder path writes v13-compatible nucleotide transcript indexes with `k <= 31`.
- `kallistors index-info` uses `Index::load` to read graph and transcript metadata. It skips
  MPHF and node payloads; successful inspection alone does not validate mapping compatibility.
  It prints the width of the records.
  Mapping loads graph lookups and EC/position data through the separate Bifrost index loaders.
- The pure Rust builder emits `dlist_size = 0` for the currently supported index surface.
- Generated indexes are intended to be format-compatible and quant-equivalent, not byte-identical
  to upstream `kallisto index` output.
- Amino-acid BUS indexes are supported with `index --aa`; distinguish mode, d-list-specific
  indexes and nonstandard upstream compile-time layouts remain outside the current builder surface.

## Lookup tables beside an index

`kallistors index` and `index-tables` write `<index>.tables`. This file is not part of the kallisto
format: other programs do not need it, and it holds nothing that cannot be computed from the index.
It starts with a magic number that changes with its layout and with the size and a sampled hash of
the index, so that tables of another index or version are recognized and ignored. Tables of an index with 16-byte records
have a magic number of their own. A file that was cut
short is an error. The arrays follow as they lie in memory on little-endian machines.
