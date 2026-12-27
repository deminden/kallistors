//! Index loading and data structures.

mod binary;
mod ec_ids;
use ec_ids::EcIds;
mod bitmap;
mod hashing;
pub(crate) mod layout;
mod minimizer_index;
pub(crate) use minimizer_index::unshown_width;
pub use minimizer_index::{MinimizerIndex, record_bytes};

use binary::{read_i32_le, read_u8, read_u32_le, read_u64_le};
pub(crate) use bitmap::append_native_to_vec as append_roaring_to_vec;
use bitmap::deserialize_native_to_vec as deserialize_roaring_to_vec;

pub mod bifrost;
pub mod builder;
mod graph_build;
mod workers;
mod writer;

pub use builder::{IndexBuildOptions, IndexBuildReport, build_index, build_index_with_report};

use std::fs::File;
use std::io::{BufReader, Cursor, Read, Seek};
use std::path::Path;

use crate::ec::EcList;
use crate::{Error, Result};
use layout::{Survey, fits, read_bytes};

/// Basic transcript metadata.
#[derive(Debug, Clone)]
pub struct TranscriptInfo {
    pub name: String,
    pub length: u32,
}

/// Loaded index metadata and lookup tables.
#[derive(Debug, Clone)]
pub struct Index {
    pub k: u32,
    pub index_version: u64,
    pub minimizer_len: Option<u32>,
    pub unitigs: Option<u64>,
    pub kmers: Option<u64>,
    pub transcripts: Vec<TranscriptInfo>,
}

impl Index {
    /// Load a kallisto index with partial parsing (metadata only).
    pub fn load(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
        let mut reader = BufReader::new(file);

        let survey = Survey::read(&mut reader)?;
        skip_nodes(&mut reader, &survey)?;
        let transcripts = read_transcripts(&mut reader, &survey)?;
        Ok(Index {
            k: survey.k as u32,
            index_version: survey.version,
            minimizer_len: Some(survey.g as u32),
            unitigs: Some(survey.nodes()),
            kmers: Some(survey.kmers),
            transcripts,
        })
    }
}

/// Extract ECs from a kallisto index by scanning node EC blocks.
pub fn extract_ec_list(path: &Path) -> Result<EcList> {
    let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
    let mut reader = BufReader::new(file);

    let survey = Survey::read(&mut reader)?;

    let mut classes: Vec<Vec<u32>> = Vec::new();
    let mut map: std::collections::HashMap<Vec<u32>, usize> = std::collections::HashMap::new();

    let mut buf = Vec::new();
    for _ in 0..survey.nodes() {
        reader.seek_relative(survey.k as i64)?;
        let node_size = read_u32_le(&mut reader)?;
        read_bytes(&mut reader, node_size.into(), &mut buf)?;

        let mut cur = Cursor::new(buf.as_slice());
        let _node_id = read_u32_le(&mut cur)?;
        let block_ecs = read_block_array_ecs(&mut cur)?;
        for ec in block_ecs {
            if !map.contains_key(&ec) {
                let id = classes.len();
                map.insert(ec.clone(), id);
                classes.push(ec);
            }
        }
    }

    Ok(EcList { classes })
}

/// Read the names and lengths after the nodes. The stored number of targets
/// includes the k-mers of the D-list.
fn read_transcripts<R: Read + Seek>(
    reader: &mut R,
    survey: &Survey,
) -> Result<Vec<TranscriptInfo>> {
    let count = i64::from(read_i32_le(reader)?) - i64::try_from(survey.dlist).unwrap_or(i64::MAX);
    let count = u64::try_from(count)
        .map_err(|_| Error::InvalidFormat("negative transcript count".into()))?;
    let left = survey.file_end - reader.stream_position()?;
    let mut transcripts = Vec::with_capacity(fits(count, 12, left, "transcripts")?);
    for _ in 0..count {
        let length = u32::try_from(read_i32_le(reader)?)
            .map_err(|_| Error::InvalidFormat("negative transcript length".into()))?;
        transcripts.push(TranscriptInfo {
            name: String::new(),
            length,
        });
    }
    let mut name = Vec::new();
    for transcript in &mut transcripts {
        let len = read_u64_le(reader)?;
        read_bytes(reader, len, &mut name)?;
        transcript.name = String::from_utf8_lossy(&name).into_owned();
    }
    let onlist = read_u64_le(reader)?;
    let left = survey.file_end - reader.stream_position()?;
    fits(onlist, 1, left, "bytes of the list of transcripts")?;
    Ok(transcripts)
}

fn skip_nodes<R: Read + Seek>(reader: &mut BufReader<R>, survey: &Survey) -> Result<()> {
    let mut left = survey.file_end - reader.stream_position()?;
    for _ in 0..survey.nodes() {
        reader.seek_relative(survey.k as i64)?;
        let size = read_u32_le(reader)?;
        left = left
            .checked_sub(survey.k as u64 + 4 + u64::from(size))
            .ok_or_else(|| Error::InvalidFormat("node payload exceeds file size".into()))?;
        reader.seek_relative(size.into())?;
    }
    Ok(())
}

pub(crate) struct EcBlock {
    pub lb: u32,
    pub ub: u32,
    pub ec: EcIds,
    pub positions: Option<PositionSets>,
}

pub(crate) enum PositionSet {
    Single(u32),
    Many(Box<[u32]>),
}

impl PositionSet {
    fn from_values(mut values: Vec<u32>) -> Self {
        match values.len() {
            0 => Self::Many(values.into_boxed_slice()),
            1 => Self::Single(values[0]),
            _ => {
                values.sort_unstable();
                values.dedup();
                Self::Many(values.into_boxed_slice())
            }
        }
    }

    pub(crate) fn min_max(&self) -> Option<(u32, u32)> {
        match self {
            Self::Single(raw) => Some((*raw, *raw)),
            Self::Many(values) => Some((*values.first()?, *values.last()?)),
        }
    }
}

fn read_block_array_ecs<R: Read>(reader: &mut R) -> Result<Vec<Vec<u32>>> {
    let blocks = read_block_array_blocks(reader)?;
    Ok(blocks.into_iter().map(|b| b.ec.into_vec()).collect())
}

pub(crate) fn read_block_array_blocks<R: Read>(reader: &mut R) -> Result<Vec<EcBlock>> {
    let flag = read_u8(reader)?;
    match flag {
        0 => Ok(Vec::new()),
        1 => {
            let lb = read_u32_le(reader)?;
            let ub = read_u32_le(reader)?;
            let ec = read_sparse_vector_ec(reader)?;
            Ok(vec![EcBlock {
                lb,
                ub,
                ec: EcIds::heap(ec.into_boxed_slice()),
                positions: None,
            }])
        }
        2 => {
            let count = read_u64_le(reader)?;
            let mut ecs = Vec::new();
            for _ in 0..count {
                let lb = read_u32_le(reader)?;
                let ub = read_u32_le(reader)?;
                let ec = read_sparse_vector_ec(reader)?;
                ecs.push(EcBlock {
                    lb,
                    ub,
                    ec: EcIds::heap(ec.into_boxed_slice()),
                    positions: None,
                });
            }
            Ok(ecs)
        }
        _ => Err(Error::InvalidFormat("invalid block array flag".into())),
    }
}

#[inline(never)]
pub(crate) fn read_block_array_blocks_with_positions(
    reader: &mut Cursor<&[u8]>,
) -> Result<Vec<EcBlock>> {
    let count = read_positional_block_count(reader)?;
    let mut blocks = Vec::with_capacity(count as usize);
    read_positional_blocks_into(reader, count, |block| blocks.push(block))?;
    Ok(blocks)
}

/// `count` as a size, if that many records of at least `each` bytes are left.
fn records_left(reader: &Cursor<&[u8]>, count: u64, each: u64) -> Result<usize> {
    let left = (reader.get_ref().len() as u64).saturating_sub(reader.position());
    fits(count, each, left, "records in a node")
}

pub(crate) fn read_positional_block_count(reader: &mut Cursor<&[u8]>) -> Result<u64> {
    let count = match read_u8(reader)? {
        0 => 0,
        1 => 1,
        2 => read_u64_le(reader)?,
        _ => return Err(Error::InvalidFormat("invalid block array flag".into())),
    };
    // Two bounds, the sizes of two parts and at least a byte of the first.
    records_left(reader, count, 25)?;
    Ok(count)
}

pub(crate) fn read_positional_blocks_into(
    reader: &mut Cursor<&[u8]>,
    count: u64,
    mut push: impl FnMut(EcBlock),
) -> Result<()> {
    for _ in 0..count {
        let lb = read_u32_le(reader)?;
        let ub = read_u32_le(reader)?;
        let (ec, positions) = read_sparse_vector_with_positions(reader)?;
        push(EcBlock {
            lb,
            ub,
            ec,
            positions: Some(positions),
        });
    }
    Ok(())
}

pub(crate) fn read_sparse_vector_ec<R: Read>(reader: &mut R) -> Result<Vec<u32>> {
    let mut buf = Vec::new();
    let size = read_u64_le(reader)?;
    read_bytes(reader, size, &mut buf)?;
    let ids = deserialize_roaring_to_vec(&buf)
        .ok_or_else(|| Error::InvalidFormat("failed to deserialize roaring bitmap".into()))?;

    let v_size = read_u64_le(reader)? as usize;
    let mut skip = [0u8; 1024];
    for _ in 0..v_size {
        let mut remaining = read_u64_le(reader)? as usize;
        while remaining != 0 {
            let chunk = remaining.min(skip.len());
            reader.read_exact(&mut skip[..chunk])?;
            remaining -= chunk;
        }
    }

    if ids.len() != v_size {
        let mut ids = ids;
        ids.sort_unstable();
        return Ok(ids);
    }
    Ok(ids)
}

// Positional nodes are already buffered by their loader. Keep serialized
// bitmap payloads borrowed while decoding them instead of copying each group
// through another temporary buffer. Every range remains checked before use.
fn read_bitmap_slice<'a>(reader: &mut Cursor<&'a [u8]>) -> Result<&'a [u8]> {
    let size = read_u64_le(reader)? as usize;
    let start = reader.position() as usize;
    let end = start.checked_add(size).ok_or_else(node_eof)?;
    let bytes = *reader.get_ref();
    let bitmap = bytes.get(start..end).ok_or_else(node_eof)?;
    reader.set_position(end as u64);
    Ok(bitmap)
}

pub(crate) fn read_sparse_vector_with_positions(
    reader: &mut Cursor<&[u8]>,
) -> Result<(EcIds, PositionSets)> {
    let ids = deserialize_roaring_to_ecids(read_bitmap_slice(reader)?)
        .ok_or_else(|| Error::InvalidFormat("failed to deserialize roaring bitmap".into()))?;
    let v_size = read_u64_le(reader)? as usize;
    if ids.len() == v_size
        && let Some(positions) = read_native_singletons(reader, v_size)
    {
        return Ok((ids, positions));
    }
    let mut positions = Vec::with_capacity(records_left(reader, v_size as u64, 8)?);
    for _ in 0..v_size {
        let raw_positions = deserialize_position_set(read_bitmap_slice(reader)?)
            .ok_or_else(|| Error::InvalidFormat("failed to deserialize roaring bitmap".into()))?;
        raw_positions
            .min_max()
            .ok_or_else(|| Error::InvalidFormat("empty position bitmap".into()))?;
        positions.push(raw_positions);
    }
    let mut ids = ids;
    if ids.len() != v_size {
        ids.sort_unstable();
    }
    if ids.len() != positions.len() {
        return Err(Error::InvalidFormat("sparse vector size mismatch".into()));
    }
    Ok((ids, PositionSets::from_values(positions)))
}

fn read_native_singletons(reader: &mut Cursor<&[u8]>, groups: usize) -> Option<PositionSets> {
    let start = reader.position() as usize;
    let end = start.checked_add(groups.checked_mul(17)?)?;
    let bytes = reader.get_ref().get(start..end)?;
    let (chunks, tail) = bytes.as_chunks::<17>();
    debug_assert!(tail.is_empty());
    // Require every complete size/tag/cardinality header. Repeated, portable,
    // padded or malformed payloads retain the general decoder and its errors.
    const PREFIX: [u8; 13] = [9, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0];
    let maximum = if groups < 4 {
        // Small groups already retain full words or check their inline bounds.
        if !chunks.iter().all(|chunk| chunk[..13] == PREFIX) {
            return None;
        }
        0
    } else {
        let mut maximum = 0;
        for chunk in chunks {
            if chunk[..13] != PREFIX {
                return None;
            }
            let raw = u32::from_le_bytes(chunk[13..17].try_into().expect("fixed native singleton"));
            maximum = maximum.max(raw & 0x7fff_ffff);
        }
        maximum
    };
    let positions = PositionSets::from_singletons_with_max(
        chunks.iter().map(|chunk| {
            u32::from_le_bytes(chunk[13..17].try_into().expect("fixed native singleton"))
        }),
        maximum,
    );
    reader.set_position(end as u64);
    Some(positions)
}

// A native singleton array already stores its complete coordinate and sign.
// Decode it directly instead of allocating and freeing a one-element Vec for
// every singleton annotation. Other representations retain the set decoder.
#[inline]
fn deserialize_position_set(buf: &[u8]) -> Option<PositionSet> {
    match buf {
        [1, 1, 0, 0, 0, a, b, c, d, ..] => {
            Some(PositionSet::Single(u32::from_le_bytes([*a, *b, *c, *d])))
        }
        _ => deserialize_roaring_to_vec(buf).map(PositionSet::from_values),
    }
}

// Positional EC ownership is immutable. Native tiny sets can construct their
// exact boxed payload directly; duplicate/unsorted, portable and other arrays
// retain the existing decoder and all of its set/error/trailing semantics.
fn deserialize_roaring_to_box(buf: &[u8]) -> Option<Box<[u32]>> {
    match buf {
        [1, 0, 0, 0, 0, ..] => return Some(Box::new([])),
        [1, 1, 0, 0, 0, a, b, c, d, ..] => {
            return Some(Box::new([u32::from_le_bytes([*a, *b, *c, *d])]));
        }
        [1, 2, 0, 0, 0, a, b, c, d, e, f, g, h, ..] => {
            let first = u32::from_le_bytes([*a, *b, *c, *d]);
            let second = u32::from_le_bytes([*e, *f, *g, *h]);
            if first < second {
                return Some(Box::new([first, second]));
            }
        }
        [1, 3, 0, 0, 0, a, b, c, d, e, f, g, h, i, j, k, l, ..] => {
            let first = u32::from_le_bytes([*a, *b, *c, *d]);
            let second = u32::from_le_bytes([*e, *f, *g, *h]);
            let third = u32::from_le_bytes([*i, *j, *k, *l]);
            if first < second && second < third {
                return Some(Box::new([first, second, third]));
            }
        }
        _ => {}
    }
    deserialize_roaring_to_vec(buf).map(Vec::into_boxed_slice)
}

// Keep native tiny ECs in the same-size inline representation instead of
// allocating a separate box. Match the existing decoder's complete-prefix,
// strict-order and trailing-byte policies; every other format retains it.
fn deserialize_roaring_to_ecids(buf: &[u8]) -> Option<EcIds> {
    #[cfg(target_pointer_width = "64")]
    match buf {
        [1, 1, 0, 0, 0, a, b, c, d, ..] => {
            let value = u32::from_le_bytes([*a, *b, *c, *d]);
            return Some(EcIds::Inline([value, value]));
        }
        [1, 2, 0, 0, 0, a, b, c, d, e, f, g, h, ..] => {
            let first = u32::from_le_bytes([*a, *b, *c, *d]);
            let second = u32::from_le_bytes([*e, *f, *g, *h]);
            if first < second {
                return Some(EcIds::Inline([first, second]));
            }
        }
        _ => {}
    }
    deserialize_roaring_to_box(buf).map(EcIds::from)
}

fn node_eof() -> Error {
    std::io::Error::new(
        std::io::ErrorKind::UnexpectedEof,
        "failed to fill whole buffer",
    )
    .into()
}

pub(crate) fn read_block_array_slice(
    bytes: &[u8],
    mut block: impl FnMut(u32, u32, &[u8]) -> Result<()>,
) -> Result<()> {
    let mut reader = Cursor::new(bytes);
    let count = match read_u8(&mut reader)? {
        0 => 0,
        1 => 1,
        2 => read_u64_le(&mut reader)?,
        _ => return Err(Error::InvalidFormat("invalid block array flag".into())),
    };
    for _ in 0..count {
        let lb = read_u32_le(&mut reader)?;
        let ub = read_u32_le(&mut reader)?;
        let size = read_u64_le(&mut reader)? as usize;
        let start = reader.position() as usize;
        let end = start.checked_add(size).ok_or_else(node_eof)?;
        let bitmap = bytes.get(start..end).ok_or_else(node_eof)?;
        block(lb, ub, bitmap)?;
        reader.set_position(end as u64);
        let positions = read_u64_le(&mut reader)?;
        for _ in 0..positions {
            let size = read_u64_le(&mut reader)? as usize;
            let start = reader.position() as usize;
            let end = start.checked_add(size).ok_or_else(node_eof)?;
            bytes.get(start..end).ok_or_else(node_eof)?;
            reader.set_position(end as u64);
        }
    }
    Ok(())
}

#[cfg(test)]
mod skipped_position_tests;

mod packed_transcripts;

pub(crate) mod scratch_pages;

mod transcript_runs;

mod block_positions;

mod position_sets;
pub(crate) use position_sets::{PositionSetRef, PositionSets};
