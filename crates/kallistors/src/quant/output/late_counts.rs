//! An abundance file whose estimated counts come last.
//!
//! Everything else in the file is known before the EM and takes much longer to
//! compress than the counts. The prepared file has zeros in their place, also
//! for bootstrap samples. Their compressed chunks, made by all threads, are
//! added at its end, and the chunk index of each dataset is directed to them. HDF5 protects the index and the superblock with checksums:
//! they tell whether both are what this code takes them for.

use std::fs;
use std::io::Write;
use std::ops::Range;
use std::path::Path;

use flate2::{Compression, write::ZlibEncoder};
use hdf5_pure::{Chunk, File};
use rayon::prelude::*;

use super::hdf5::{BootstrapLayout, CHUNK, H5QuantOutput, build_h5, h5_error};
use crate::{Error, Result};

/// Superblock of version 2 or 3: where it has the file's size and its checksum.
const FILE_SIZE: usize = 28;
const SUPERBLOCK_SUM: usize = 44;
/// Before the first entry of a chunk index: signature, version, client and the
/// address of its header.
const INDEX_PREFIX: usize = 14;

/// An abundance file that lacks only its estimated counts.
pub struct PreparedH5 {
    bytes: Vec<u8>,
    /// Of the counts and of each bootstrap sample.
    indexes: Vec<ChunkIndex>,
    targets: usize,
}

struct ChunkIndex {
    /// Where the index is, up to its checksum.
    bytes: Range<usize>,
    /// Bytes per chunk: address, stored size and filter mask.
    entry: usize,
}

impl PreparedH5 {
    /// Prepare the file for `output`, whose estimated counts, also those of
    /// bootstrap samples, must be zeros.
    /// `None` with few targets or if the file has another structure than
    /// expected; it then has to be written as a whole.
    pub fn new(output: H5QuantOutput<'_>) -> Result<Option<Self>> {
        let targets = output.target_lengths.len();
        if targets <= CHUNK {
            // A single chunk has no index.
            return Ok(None);
        }
        let samples = output.bootstrap_est_counts.len();
        let bytes = build_h5(BootstrapLayout::Vectors, output)?;
        let file = File::from_bytes(bytes.clone()).map_err(h5_error)?;
        let chunks = std::iter::once("est_counts".into())
            .chain((0..samples).map(|i| format!("bootstrap/bs{i}")))
            .map(|name| file.dataset(&name).and_then(|counts| counts.chunks()))
            .collect::<std::result::Result<Vec<_>, _>>()
            .map_err(h5_error)?;
        drop(file);
        if chunks.iter().any(|c| c.len() != targets.div_ceil(CHUNK)) {
            return Ok(None);
        }
        let superblock = bytes.starts_with(b"\x89HDF\r\n\x1a\n")
            && matches!(bytes.get(8..10), Some([2 | 3, 8]))
            && bytes[FILE_SIZE..][..8] == (bytes.len() as u64).to_le_bytes()
            && has_checksum(&bytes, 0..SUPERBLOCK_SUM);
        if !superblock {
            return Ok(None);
        }
        let indexes: Option<Vec<_>> = chunks.iter().map(|c| find_index(&bytes, c)).collect();
        Ok(indexes.map(|indexes| Self {
            bytes,
            indexes,
            targets,
        }))
    }

    /// Add the counts, and those of each bootstrap sample, and write the file.
    /// Runs on the current thread pool.
    pub fn write(
        mut self,
        path: &Path,
        est_counts: &[f64],
        bootstrap_est_counts: &[Vec<f64>],
    ) -> Result<()> {
        let bootstraps = bootstrap_est_counts.iter().map(Vec::as_slice);
        let datasets: Vec<&[f64]> = std::iter::once(est_counts).chain(bootstraps).collect();
        if datasets.len() != self.indexes.len() || datasets.iter().any(|d| d.len() != self.targets)
        {
            return Err(Error::InvalidFormat("HDF5 output: result size".into()));
        }
        let chunks: Vec<&[f64]> = datasets.iter().flat_map(|d| d.chunks(CHUNK)).collect();
        let packed = chunks
            .into_par_iter()
            .map_init(
                || Vec::with_capacity(CHUNK * 8),
                |raw, counts| {
                    raw.clear();
                    raw.extend(counts.iter().flat_map(|count| count.to_le_bytes()));
                    // The last chunk is stored in full, too.
                    raw.resize(CHUNK * 8, 0);
                    let mut encoder = ZlibEncoder::new(Vec::new(), Compression::new(1));
                    encoder.write_all(raw)?;
                    encoder.finish()
                },
            )
            .collect::<std::io::Result<Vec<_>>>()?;
        let mut end = self.bytes.len();
        let indexes = std::mem::take(&mut self.indexes);
        for (index, packed) in indexes
            .iter()
            .zip(packed.chunks(self.targets.div_ceil(CHUNK)))
        {
            for (chunk, packed) in packed.iter().enumerate() {
                let at = index.bytes.start + INDEX_PREFIX + chunk * index.entry;
                // Sizes are stored with as many bytes as the largest may need.
                let place = &mut self.bytes[at..at + index.entry - 4];
                place[..8].copy_from_slice(&(end as u64).to_le_bytes());
                let width = place.len() - 8;
                place[8..].copy_from_slice(&packed.len().to_le_bytes()[..width]);
                end += packed.len();
            }
            self.sign(index.bytes.clone());
        }
        self.bytes[FILE_SIZE..][..8].copy_from_slice(&(end as u64).to_le_bytes());
        self.sign(0..SUPERBLOCK_SUM);
        let mut file = fs::File::create(path)?;
        file.write_all(&self.bytes)?;
        packed.iter().try_for_each(|chunk| file.write_all(chunk))?;
        Ok(())
    }

    fn sign(&mut self, part: Range<usize>) {
        let sum = checksum(&self.bytes[part.clone()]).to_le_bytes();
        self.bytes[part.end..][..4].copy_from_slice(&sum);
    }
}

/// The index of `chunks`.
fn find_index(bytes: &[u8], chunks: &[Chunk]) -> Option<ChunkIndex> {
    let [first, second, ..] = chunks else {
        return None;
    };
    memchr::memmem::find_iter(bytes, &first.address().get().to_le_bytes()).find_map(|at| {
        let start = at.checked_sub(INDEX_PREFIX)?;
        if !bytes[start..].starts_with(b"FADB") {
            return None;
        }
        // The address, a size of up to eight bytes and the filter mask.
        let entry = (13..=20)
            .find(|entry| bytes[at + entry..].starts_with(&second.address().get().to_le_bytes()))?;
        let index = start..at + chunks.len() * entry;
        has_checksum(bytes, index.clone()).then_some(ChunkIndex {
            bytes: index,
            entry,
        })
    })
}

fn has_checksum(bytes: &[u8], part: Range<usize>) -> bool {
    let sum = bytes.get(part.end..part.end + 4);
    sum.is_some_and(|sum| *sum == checksum(&bytes[part]).to_le_bytes())
}

/// The checksum of HDF5 metadata: Bob Jenkins' `hashlittle` of lookup3, which
/// is in the public domain, started from zero.
fn checksum(data: &[u8]) -> u32 {
    let mut state = [0xdead_beef_u32.wrapping_add(data.len() as u32); 3];
    let Some(body) = data.len().checked_sub(1).map(|len| len / 12 * 12) else {
        return state[2];
    };
    let add = |state: &mut [u32; 3], bytes: &[u8]| {
        for (word, bytes) in state.iter_mut().zip(bytes.chunks(4)) {
            let mut value = [0; 4];
            value[..bytes.len()].copy_from_slice(bytes);
            *word = word.wrapping_add(u32::from_le_bytes(value));
        }
    };
    for block in data[..body].chunks(12) {
        add(&mut state, block);
        let [a, b, c] = &mut state;
        for rotation in [4, 6, 8, 16, 19, 4] {
            *a = a.wrapping_sub(*c) ^ c.rotate_left(rotation);
            *c = c.wrapping_add(*b);
            (*a, *b, *c) = (*b, *c, *a);
        }
    }
    add(&mut state, &data[body..]);
    let [a, b, c] = &mut state;
    for rotation in [14, 11, 25, 16, 4, 14, 24] {
        *c = (*c ^ *b).wrapping_sub(b.rotate_left(rotation));
        (*a, *b, *c) = (*b, *c, *a);
    }
    // Seven steps leave the word that was changed last in front.
    *b
}

#[cfg(test)]
mod tests {
    use super::checksum;

    #[test]
    fn checksum_has_the_published_values() {
        // From the self-test in lookup3.c.
        assert_eq!(checksum(b""), 0xdead_beef);
        assert_eq!(checksum(b"Four score and seven years ago"), 0x1777_0551);
    }
}
