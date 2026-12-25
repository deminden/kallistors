mod buckets;
mod candidate_cache;
pub(crate) use candidate_cache::CachedBucket;
pub(crate) use encoded::EncodedUnitigs;

/// Packed graph sequences for unit tests of structures built from them.
#[cfg(test)]
pub(crate) fn encoded_unitigs_for_test(
    unitigs: &[Vec<u8>],
    km_unitigs: &[Vec<u8>],
    g: usize,
) -> EncodedUnitigs {
    precompute_encoded_unitigs(unitigs, km_unitigs, g, None)
}
mod block_annotations;
mod decoding;
mod ec_storage;
mod minz_positions;
mod positional_arena;
mod positional_parallel;
use positional_arena::{EcBlocksBuilder, OwnedEcBlocks};
mod encoded;
mod large_one_pass;
mod loader;
mod loader_probe;
mod tables;
pub use tables::{index_tables_path, load_with_tables, write_index_tables};

use block_annotations::BlockStrands;
use buckets::{
    UnitigBlockState, advance_unitig_state, build_kmer_pos_index, populate_kmer_minimizer_counts,
    populate_kmer_minimizer_storage, populate_unitig_minimizer_counts,
    populate_unitig_minimizer_storage, precompute_encoded_unitigs,
};
#[cfg(test)]
use decoding::append_compressed_words;
use decoding::{append_buffered_compressed, decode_compressed_sequence, decode_kmer};
#[cfg(test)]
use ec_storage::FlatEcBlocks;
use ec_storage::{FlatEcIndex, Node, SelectiveFallbackKmerIndex};
#[cfg(test)]
use encoded::EncodedSequence;
use encoded::{EncodedBaseStore, SequenceMetadata};
use loader::build_bifrost_index_with_positions_threaded_impl;
use minz_positions::{MinzOffsets, MinzPositionIndex};

#[path = "bifrost/positions.rs"]
mod load_positions;
#[path = "bifrost/one_pass.rs"]
mod one_pass;
use load_positions::BitmapPositions;
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::ops::Index;
use std::path::Path;
use std::sync::atomic::{AtomicU16, AtomicU64, AtomicUsize, Ordering};

use rayon::ThreadPool;
use rayon::ThreadPoolBuilder;
use rayon::prelude::*;
use rdst::RadixSort;

use crate::dna::BASE_CODES;
#[cfg(test)]
use crate::dna::INVALID_BASE_CODE;
use crate::index::bifrost::{BooPhf, read_bitcontainer_values};
use crate::index::read_block_array_blocks;
use crate::timing::{self, Stage};
use crate::{Error, Result};

use super::ec::encode_kmer_pair;
use super::fingerprints::{BucketCountKey, TaggedBucket};
use super::io::{read_i32_le, read_u32_le, read_u64_le};
use super::{KmerEcIndex, read_onlist_with_lengths};

pub type KmerPosIndex = HashMap<u64, Vec<(usize, usize, bool)>>;

/// Hash for packed k-mers. Read mapping probes these tables once or more per
/// k-mer, and their keys come from the index, so a keyed hash buys nothing.
#[derive(Clone, Default)]
pub struct KmerHasher(u64);
impl std::hash::Hasher for KmerHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.write_u64(self.0 ^ u64::from(byte));
        }
    }
    #[inline]
    fn write_u64(&mut self, value: u64) {
        // The table takes its slot from the low bits and its tag from the top.
        let mixed = (value ^ (value >> 32)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = mixed ^ (mixed >> 32);
    }
}
pub type KmerHash = std::hash::BuildHasherDefault<KmerHasher>;

const LOAD_BATCH_POSITIONS: usize = 1 << 20;
const LOAD_MIN_PAR_CHUNK: usize = 1 << 14;

const DECODED_BYTE_BASES: [[u8; 4]; 256] = {
    let mut table = [[0; 4]; 256];
    let mut byte = 0;
    while byte < 256 {
        let mut pos = 0;
        while pos < 4 {
            table[byte][pos] = b"ACGT"[(byte >> (pos * 2)) & 3];
            pos += 1;
        }
        byte += 1;
    }
    table
};

static NEXT_CACHE_ID: AtomicU64 = AtomicU64::new(1);

pub struct BifrostIndex {
    pub(crate) cache_id: u64,
    pub index_version: u64,
    pub k: usize,
    pub g: usize,
    // Packed loaders may leave ASCII vectors empty. Accessors use encoded
    // metadata for node counts and decode bases only when a caller needs them.
    pub unitigs: Vec<Vec<u8>>,
    pub km_unitigs: Vec<Vec<u8>>,
    pub h_kmers: Vec<Vec<u8>>,
    pub h_kmer_map: Option<HashMap<u64, usize, KmerHash>>,
    pub dlist: Option<HashSet<u64, KmerHash>>,
    pub(crate) encoded_unitigs: EncodedUnitigs,
    /// Graph k-mer membership filter, built during loading when enabled.
    pub(crate) kmer_filter: Option<std::sync::Arc<super::core::KmerFilter>>,
    pub kmer_pos_index: Option<KmerPosIndex>,
    pub kmer_index: Option<KmerEcIndex>,
    pub(crate) flat_ec: FlatEcIndex,
    pub minz_positions: MinzPositionIndex,
    large_candidate_cache: Vec<candidate_cache::CachedBucket>,
    candidate_cache_slots: Vec<u32>,
    pub(crate) minz_fingerprints: Vec<u16>,
    pub mphf: BooPhf,
    pub(crate) selective_fallback_kmers: SelectiveFallbackKmerIndex,
    pub onlist: Option<Vec<bool>>,
    /// `onlist` admits every transcript, established by `prepare_read_mapping`.
    pub(crate) onlist_full: bool,
    pub transcript_lengths: Vec<u32>,
    pub transcript_names: Vec<String>,
    deferred_names: Option<super::onlist::TranscriptNames>,
    pub shade_to_color: Vec<Option<u32>>,
    pub shade_sequences: Vec<bool>,
    pub use_shade: bool,
}

impl BifrostIndex {
    /// Whether the D-list has any k-mer of a read, also one that mapping skips.
    #[inline]
    pub(super) fn read_meets_dlist(&self, seq: &[u8]) -> bool {
        self.dlist.as_ref().is_some_and(|dlist| {
            let mut cursor = super::ec::KmerPairCursor::new(self.k);
            seq.windows(self.k).enumerate().any(|(pos, kmer)| {
                let codes = cursor.encode(kmer, pos);
                codes.is_some_and(|(forward, reverse)| dlist.contains(&forward.min(reverse)))
            })
        })
    }

    /// Request a minimizer's position descriptor and fingerprint.
    #[inline]
    pub(crate) fn prefetch_minimizer(&self, bucket: usize) {
        if let Some(entry) = self
            .minz_positions
            .inline
            .as_ref()
            .and_then(|e| e.get(bucket))
        {
            crate::util::prefetch(entry);
        }
    }

    /// Whether the index came with its lookup tables.
    #[doc(hidden)]
    pub fn has_tables(&self) -> bool {
        matches!(
            self.encoded_unitigs.unitig_bases.metadata,
            encoded::SequenceMetadata::Nodes(..)
        )
    }

    /// For callers that look at single transcripts of a list.
    #[inline]
    pub(crate) fn assert_plain_lists(&self) {
        assert!(
            !self.flat_ec.blocks_in_nodes(),
            "this index was loaded for batched counting only"
        );
    }

    /// Request the fingerprint of a minimizer bucket.
    #[inline]
    pub(crate) fn prefetch_fingerprint(&self, bucket: usize) {
        if let Some(fingerprint) = self.minz_fingerprints.get(bucket) {
            crate::util::prefetch(fingerprint);
        }
    }

    /// Request the records that locate a unitig's bases and EC blocks.
    #[inline]
    pub(crate) fn prefetch_unitig(&self, unitig_id: usize) {
        if let encoded::SequenceMetadata::Nodes(nodes, _) =
            &self.encoded_unitigs.unitig_bases.metadata
        {
            if let Some(node) = nodes.get(unitig_id) {
                crate::util::prefetch(node);
            }
            if self.flat_ec.blocks_in_nodes() {
                return;
            }
        }
        if let encoded::SequenceMetadata::Compact(records)
        | encoded::SequenceMetadata::InlineShort(records) =
            &self.encoded_unitigs.unitig_bases.metadata
            && let Some(record) = records.get(unitig_id)
        {
            crate::util::prefetch(record);
        }
        self.flat_ec.prefetch_offsets(unitig_id);
    }

    /// Request what checking a k-mer against each of these positions reads
    /// first, or, with `bases`, reads next.
    #[inline]
    pub(crate) fn prefetch_candidates(&self, positions: &[u64], bases: bool) {
        for &position in positions {
            let (uid, relative, km) = crate::index::bifrost::decode_pos_id(position);
            if km || (position >> 32) as u32 == u32::MAX {
                continue;
            }
            if bases {
                self.prefetch_bases(uid as usize, relative as usize);
            } else {
                self.prefetch_unitig(uid as usize);
            }
        }
    }

    /// Request the bases of the k-mer at `position` of a unitig.
    #[inline]
    pub(crate) fn prefetch_bases(&self, unitig_id: usize, position: usize) {
        let bases = &self.encoded_unitigs.unitig_bases;
        if let Some((offset, _)) = bases.metadata.get(unitig_id)
            && let Some(word) = bases.values.get(offset + position / 32)
        {
            crate::util::prefetch(word);
        }
    }

    #[doc(hidden)]
    pub fn take_transcript_names(&mut self) -> super::onlist::TranscriptNames {
        self.deferred_names.take().unwrap_or_else(|| {
            super::onlist::TranscriptNames::eager(std::mem::take(&mut self.transcript_names))
        })
    }
    /// Release graph storage after all mapping workers have joined. All bytes
    /// remain owned through normal deallocation; only unused pages are reset.
    #[doc(hidden)]
    pub fn retire(self) {
        self.encoded_unitigs.unitig_bases.retire();
        self.encoded_unitigs.km_bases.retire();
        self.flat_ec.unitig_block_offsets.retire();
        self.flat_ec.blocks.retire();
        crate::index::scratch_pages::retire(self.flat_ec.ec_values);
        self.minz_positions.retire();
        crate::index::scratch_pages::retire(self.minz_fingerprints);
        self.mphf.retire_storage();
        crate::index::scratch_pages::retire(self.unitigs);
        crate::index::scratch_pages::retire(self.km_unitigs);
        crate::index::scratch_pages::retire(self.h_kmers);
        self.flat_ec.owned_ec_blocks.retire();
    }

    /// Number of ordinary graph nodes, independent of decoded sequence storage.
    #[inline]
    pub fn unitig_count(&self) -> usize {
        self.encoded_unitigs.unitig_bases.metadata.len()
    }

    /// Return ordinary graph bases, decoding packed storage only when the
    /// counting loader has released its duplicate ASCII sequence.
    pub fn unitig_sequence(&self, id: usize) -> Option<Cow<'_, [u8]>> {
        decoded_graph_sequence(&self.unitigs, &self.encoded_unitigs.unitig_bases, id)
    }
    /// Number of fixed-length graph nodes, independent of ASCII storage.
    #[inline]
    pub fn km_unitig_count(&self) -> usize {
        self.encoded_unitigs.km_bases.metadata.len()
    }
    /// Return fixed-length graph bases, decoding packed storage on demand.
    pub fn km_unitig_sequence(&self, id: usize) -> Option<Cow<'_, [u8]>> {
        decoded_graph_sequence(&self.km_unitigs, &self.encoded_unitigs.km_bases, id)
    }

    pub fn has_strand_annotations(&self) -> bool {
        self.flat_ec
            .owned_ec_blocks
            .iter()
            .flat_map(|blocks| blocks.iter())
            .any(|block| {
                block
                    .positions
                    .as_ref()
                    .is_some_and(|positions| positions.len() > 0)
            })
    }
}

fn decoded_graph_sequence<'a>(
    raw: &'a [Vec<u8>],
    packed: &'a EncodedBaseStore,
    id: usize,
) -> Option<Cow<'a, [u8]>> {
    if let Some(raw) = raw.get(id)
        && !raw.is_empty()
    {
        return Some(Cow::Borrowed(raw));
    }
    let seq = packed.sequence(id)?;
    Some(Cow::Owned(
        (0..seq.len)
            .map(|i| b"ACGT"[seq.kmer_at(i, 1).expect("validated packed base") as usize])
            .collect(),
    ))
}

pub fn build_bifrost_index(path: &Path) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded(path, false, 1)
}

/// Give the abundant k-mer of a node its row in `map` and its slot among `slots`.
/// `write` fills the slot from the k-mer's forward code.
fn associate_abundant<T>(
    slots: &mut [T],
    map: &mut HashMap<u64, usize, KmerHash>,
    base: usize,
    node_row: usize,
    node_kmer: &[u8],
    write: impl FnOnce(&mut T, u64),
) -> Result<()> {
    let (forward, reverse) = encode_kmer_pair(node_kmer)
        .ok_or_else(|| Error::InvalidFormat("invalid abundant node k-mer".into()))?;
    let id = map
        .get_mut(&forward.min(reverse))
        .ok_or_else(|| Error::InvalidFormat("abundant node k-mer absent from graph".into()))?;
    let slot = node_row
        .checked_sub(base)
        .and_then(|offset| slots.get_mut(offset))
        .ok_or_else(|| Error::InvalidFormat("abundant node out of range".into()))?;
    write(slot, forward);
    *id = node_row;
    Ok(())
}

fn associate_abundant_node(
    kmers: &mut [Vec<u8>],
    map: &mut HashMap<u64, usize, KmerHash>,
    base: usize,
    node_row: usize,
    node_kmer: &[u8],
) -> Result<()> {
    associate_abundant(kmers, map, base, node_row, node_kmer, |slot, _| {
        slot.copy_from_slice(node_kmer);
    })
}

fn associate_abundant_word(
    words: &mut [u64],
    map: &mut HashMap<u64, usize, KmerHash>,
    base: usize,
    node_row: usize,
    node_kmer: &[u8],
) -> Result<()> {
    associate_abundant(words, map, base, node_row, node_kmer, |slot, forward| {
        *slot = forward
            .checked_shl((64 - 2 * node_kmer.len()) as u32)
            .unwrap_or(0);
    })
}

/// Load a flat counting index without duplicate EC blocks. Positional loading retains
/// the nested metadata needed for fragment/strand filters. Alternate k-mer scanners
/// and detailed hit tracing should use the full index loader instead.
pub fn build_bifrost_index_quant_threaded(
    path: &Path,
    load_positional_info: bool,
    threads: usize,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(
        path,
        load_positional_info,
        threads,
        load_positional_info,
        false,
        false,
        true,
    )
}

/// Load a counting index using packed graph sequences without ASCII copies.
/// Use `unitig_count` / `km_unitig_count` for identifiers and the matching
/// sequence helpers for cold decoding. Full loaders retain ASCII graph fields.
#[doc(hidden)]
pub fn build_bifrost_index_quant_packed_threaded(
    path: &Path,
    threads: usize,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(path, false, threads, false, true, false, true)
}

#[doc(hidden)]
pub fn build_bifrost_index_quant_deferred_threaded(
    path: &Path,
    threads: usize,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(path, false, threads, false, true, true, true)
}

/// Load positional and strand annotations while keeping graph bases packed.
/// Diagnostic and alternate scanners retain their full graph loader.
#[doc(hidden)]
pub fn build_bifrost_index_positional_packed_threaded(
    path: &Path,
    threads: usize,
    defer_names: bool,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(
        path,
        true,
        threads,
        true,
        true,
        defer_names,
        true,
    )
}

/// Load a packed index for BUS counting, with transcript names deferred.
/// BUS mapping does not probe the graph k-mer filter, so it is not built.
#[doc(hidden)]
pub fn build_bifrost_index_bus_packed_threaded(
    path: &Path,
    load_positional_info: bool,
    threads: usize,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(
        path,
        load_positional_info,
        threads,
        load_positional_info,
        true,
        true,
        false,
    )
}

pub fn build_bifrost_index_with_kmer_pos(
    path: &Path,
    load_positional_info: bool,
) -> Result<BifrostIndex> {
    let mut index = build_bifrost_index_with_positions_threaded(path, load_positional_info, 1)?;
    index.kmer_pos_index = Some(build_kmer_pos_index(&index));
    Ok(index)
}

pub fn build_bifrost_index_with_positions(
    path: &Path,
    load_positional_info: bool,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded(path, load_positional_info, 1)
}

pub fn build_bifrost_index_threaded(path: &Path, threads: usize) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded(path, false, threads)
}

pub fn build_bifrost_index_with_kmer_pos_threaded(
    path: &Path,
    load_positional_info: bool,
    threads: usize,
) -> Result<BifrostIndex> {
    let mut index =
        build_bifrost_index_with_positions_threaded(path, load_positional_info, threads)?;
    index.kmer_pos_index = Some(build_kmer_pos_index(&index));
    Ok(index)
}

pub fn build_bifrost_index_with_positions_threaded(
    path: &Path,
    load_positional_info: bool,
    threads: usize,
) -> Result<BifrostIndex> {
    build_bifrost_index_with_positions_threaded_impl(
        path,
        load_positional_info,
        threads,
        true,
        false,
        false,
        true,
    )
}

struct KmerLoadContext<'a> {
    km_bases: &'a EncodedBaseStore,
    g: usize,
    km_glen: usize,
    mphf: &'a BooPhf,
}

#[cfg(test)]
fn base_code(base: u8) -> Option<u64> {
    let code = BASE_CODES[base as usize];
    if code == INVALID_BASE_CODE {
        None
    } else {
        Some(u64::from(code))
    }
}

#[cfg(test)]
fn encode_word_pair(seq: &[u8]) -> Option<(u64, u64)> {
    if seq.is_empty() {
        return Some((0, 0));
    }
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let last = seq.len() - 1;
    for (i, &base) in seq.iter().enumerate() {
        let code = base_code(base)?;
        fwd |= code << (62 - ((i & 0x1f) << 1));
        rev |= (3 - code) << (62 - (((last - i) & 0x1f) << 1));
    }
    Some((fwd, rev))
}

#[inline]
fn minimizer_count(seq_len: usize, g: usize) -> usize {
    if g == 0 || seq_len < g {
        0
    } else {
        seq_len - g + 1
    }
}

#[cfg(test)]
fn compute_minimizer_reps_into(seq: &[u8], g: usize, out: &mut [[u8; 8]]) {
    if out.is_empty() {
        return;
    }

    debug_assert_eq!(out.len(), minimizer_count(seq.len(), g));

    let Some((mut fwd, mut rev)) = encode_word_pair(&seq[..g]) else {
        return;
    };
    let tail_shift = 64usize.saturating_sub(g * 2);
    let high_mask = if g == 32 {
        u64::MAX
    } else {
        (!0u64) << tail_shift
    };

    out[0] = fwd.min(rev).to_le_bytes();

    for (dst, &base) in out.iter_mut().skip(1).zip(&seq[g..]) {
        let code = BASE_CODES[base as usize];
        if code == INVALID_BASE_CODE {
            return;
        }
        let code = u64::from(code);
        let comp = 3 - code;
        fwd = ((fwd << 2) & high_mask) | (code << tail_shift);
        rev = ((rev >> 2) & high_mask) | (comp << 62);
        *dst = fwd.min(rev).to_le_bytes();
    }
}

fn pack_bases_into(seq: &[u8], out: &mut [u64]) {
    debug_assert_eq!(seq.len().div_ceil(32), out.len());
    for (chunk, word) in seq.chunks(32).zip(out) {
        let mut encoded = 0u64;
        for &base in chunk {
            encoded = (encoded << 2) | u64::from(BASE_CODES[base as usize] & 3);
        }
        *word = encoded << ((32 - chunk.len()) * 2);
    }
}

#[cfg(test)]
#[path = "bifrost/packed_base_tests.rs"]
mod packed_base_tests;

pub(super) fn read_unitig_sequences<R: Read + Seek>(
    reader: &mut R,
    dbg_start: u64,
    dbg_size: u64,
    k: u32,
    kmer_bytes: usize,
) -> Result<(Vec<Vec<u8>>, usize)> {
    reader.seek(SeekFrom::Start(dbg_start))?;
    let _file_format_version = read_u64_le(reader)?;
    let _k = read_i32_le(reader)?;
    let _g = read_i32_le(reader)?;

    let v_unitigs_sz = read_u64_le(reader)?;
    let mut seqs: Vec<Vec<u8>> = Vec::with_capacity(v_unitigs_sz as usize);
    for _ in 0..v_unitigs_sz {
        let len = read_u64_le(reader)? as usize;
        let data_sz = len.div_ceil(4);
        let mut data = vec![0u8; data_sz];
        reader.read_exact(&mut data)?;
        seqs.push(decode_compressed_sequence(&data, len));
    }

    let km_unitigs_sz = read_u64_le(reader)?;
    for _ in 0..km_unitigs_sz {
        let mut buf = vec![0u8; kmer_bytes];
        reader.read_exact(&mut buf)?;
        seqs.push(decode_kmer(&buf, k as usize));
    }

    let abundant_base = seqs.len();
    let h_kmers_ccov_sz = read_u64_le(reader)?;
    for _ in 0..h_kmers_ccov_sz {
        let mut buf = vec![0u8; kmer_bytes];
        reader.read_exact(&mut buf)?;
        seqs.push(decode_kmer(&buf, k as usize));
    }

    reader.seek(SeekFrom::Start(dbg_start + dbg_size))?;
    Ok((seqs, abundant_base))
}

#[cfg(test)]
#[path = "bifrost/loader_order_tests.rs"]
mod loader_order_tests;
