//! An abundance file whose estimated counts come last.
//!
//! Everything else in the file is known before the EM and takes much longer to
//! compress than the counts. The prepared file has zeros in their place. Their
//! compressed chunks are added at its end, and the dataset's chunk index is
//! directed to them. HDF5 protects the index and the superblock with checksums:
//! they tell whether both are what this code takes them for.

use std::fs;
use std::io::Write;
use std::ops::Range;
use std::path::Path;

use flate2::{Compression, write::ZlibEncoder};
use hdf5_pure::{Chunk, File};

use super::hdf5::{CHUNK, H5QuantOutput, build_h5, h5_error};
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
    /// The chunk index of the counts, up to its checksum.
    index: Range<usize>,
    /// Bytes per chunk in the index: address, stored size and filter mask.
    entry: usize,
    targets: usize,
}

impl PreparedH5 {
    /// Prepare the file for `output`, whose estimated counts must be zeros.
    /// `None` with few targets or if the file has another structure than
    /// expected; it then has to be written as a whole.
    pub fn new(output: H5QuantOutput<'_>) -> Result<Option<Self>> {
        let targets = output.target_lengths.len();
        if targets <= CHUNK {
            // A single chunk has no index.
            return Ok(None);
        }
        let bytes = build_h5(output)?;
        let file = File::from_bytes(bytes.clone()).map_err(h5_error)?;
        let chunks = file
            .dataset("est_counts")
            .and_then(|counts| counts.chunks())
            .map_err(h5_error)?;
        drop(file);
        if chunks.len() != targets.div_ceil(CHUNK) {
            return Ok(None);
        }
        let superblock = bytes.starts_with(b"\x89HDF\r\n\x1a\n")
            && matches!(bytes.get(8..10), Some([2 | 3, 8]))
            && bytes[FILE_SIZE..][..8] == (bytes.len() as u64).to_le_bytes()
            && has_checksum(&bytes, 0..SUPERBLOCK_SUM);
        let index = superblock.then(|| find_index(&bytes, &chunks)).flatten();
        Ok(index.map(|(index, entry)| Self {
            bytes,
            index,
            entry,
            targets,
        }))
    }

    /// Add the counts and write the file.
    pub fn write(mut self, path: &Path, est_counts: &[f64]) -> Result<()> {
        if est_counts.len() != self.targets {
            return Err(Error::InvalidFormat("HDF5 output: result size".into()));
        }
        let mut raw = Vec::with_capacity(CHUNK * 8);
        for (chunk, counts) in est_counts.chunks(CHUNK).enumerate() {
            raw.clear();
            raw.extend(counts.iter().flat_map(|count| count.to_le_bytes()));
            // The last chunk is stored in full, too.
            raw.resize(CHUNK * 8, 0);
            let start = self.bytes.len();
            let mut encoder = ZlibEncoder::new(&mut self.bytes, Compression::new(1));
            encoder.write_all(&raw)?;
            encoder.finish()?;
            let size = (self.bytes.len() - start) as u64;
            let at = self.index.start + INDEX_PREFIX + chunk * self.entry;
            // Sizes are stored with as many bytes as the largest may need.
            let place = &mut self.bytes[at..at + self.entry - 4];
            place[..8].copy_from_slice(&(start as u64).to_le_bytes());
            let width = place.len() - 8;
            place[8..].copy_from_slice(&size.to_le_bytes()[..width]);
        }
        self.sign(self.index.clone());
        let size = self.bytes.len() as u64;
        self.bytes[FILE_SIZE..][..8].copy_from_slice(&size.to_le_bytes());
        self.sign(0..SUPERBLOCK_SUM);
        fs::write(path, self.bytes)?;
        Ok(())
    }

    fn sign(&mut self, part: Range<usize>) {
        let sum = checksum(&self.bytes[part.clone()]).to_le_bytes();
        self.bytes[part.end..][..4].copy_from_slice(&sum);
    }
}

/// Where the index of `chunks` is, and how long its entries are.
fn find_index(bytes: &[u8], chunks: &[Chunk]) -> Option<(Range<usize>, usize)> {
    let [first, second, ..] = chunks else {
        return None;
    };
    memchr::memmem::find_iter(bytes, &first.address.to_le_bytes()).find_map(|at| {
        let start = at.checked_sub(INDEX_PREFIX)?;
        if !bytes[start..].starts_with(b"FADB") {
            return None;
        }
        // The address, a size of up to eight bytes and the filter mask.
        let entry = (13..=20)
            .find(|entry| bytes[at + entry..].starts_with(&second.address.to_le_bytes()))?;
        let index = start..at + chunks.len() * entry;
        has_checksum(bytes, index.clone()).then_some((index, entry))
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
