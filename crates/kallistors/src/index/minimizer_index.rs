//! The minimizers of an index as they are stored, for tools that inspect one.

use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

use super::bifrost::{BooPhf, encode_minimizer_rep, read_bitcontainer};
use super::binary::read_u64_le;
use super::layout::{
    self, RecordWidth, Survey, damaged, dlist_width, fits, graph_width, read_bytes,
    read_special_minimizers, settle_hash, vote_on_hash,
};
use crate::{Error, Result};

/// The graph of an index as text, with its minimizers and their hash function.
pub struct MinimizerIndex {
    pub k: usize,
    pub g: usize,
    pub unitigs: Vec<Vec<u8>>,
    pub km_unitigs: Vec<Vec<u8>>,
    /// Numbers of the minimizers among all g-mers of the unitigs, in parts of
    /// 2^32.
    pub unitig_minimizers: Vec<Vec<u32>>,
    /// The same for the unitigs of one k-mer.
    pub km_minimizers: Vec<Vec<u32>>,
    pub mphf: BooPhf,
}

impl MinimizerIndex {
    pub fn load(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
        let mut reader = BufReader::with_capacity(1 << 20, file);
        let header = layout::read_header(&mut reader)?;
        let (k, g) = (header.k, header.g);
        if k > 32 {
            return Err(Error::UnsupportedFeature("k-mer length > 32".into()));
        }
        let left = |reader: &mut BufReader<File>| -> Result<u64> {
            Ok(header.graph_end.saturating_sub(reader.stream_position()?))
        };
        let count = read_u64_le(&mut reader)?;
        let mut unitigs = Vec::with_capacity(fits(count, 8, left(&mut reader)?, "unitigs")?);
        let mut data = Vec::new();
        for _ in 0..count {
            let len = read_u64_le(&mut reader)?;
            read_bytes(&mut reader, len.div_ceil(4), &mut data)?;
            unitigs.push(unpack(&data, len as usize));
        }
        let mut width = graph_width(&mut reader, header.graph_end, count)?;
        let record = width.unwrap_or(RecordWidth::Eight);
        let km_count = read_u64_le(&mut reader)?;
        let mut km_unitigs = Vec::new();
        for _ in 0..km_count {
            let word = record.read(&mut reader)?;
            km_unitigs.push(
                (0..k)
                    .map(|i| b"ACGT"[(word >> (62 - 2 * i) & 3) as usize])
                    .collect(),
            );
        }
        let abundant = read_u64_le(&mut reader)?;
        for _ in 0..abundant {
            record.read(&mut reader)?;
        }
        // The mark, a checksum, the three counts and that of all minimizers.
        reader.read_exact(&mut [0; 48])?;
        let mut bitmaps = || -> Result<Vec<Vec<u32>>> {
            let count = read_u64_le(&mut reader)?;
            fits(count, 8, left(&mut reader)?, "bitmaps")?;
            (0..count)
                .map(|_| {
                    let room = left(&mut reader)?;
                    read_bitcontainer(&mut reader, room)
                })
                .collect()
        };
        let unitig_minimizers = bitmaps()?;
        let km_minimizers = bitmaps()?;
        read_special_minimizers(&mut reader, header.graph_end, &mut width)?;
        reader.seek(SeekFrom::Start(header.graph_end))?;
        let size = read_u64_le(&mut reader)?;
        read_bytes(&mut reader, size, &mut data)?;
        let mut mphf = BooPhf::load_section(&mut data.as_slice(), size, &mut width)?;
        let dlist = read_u64_le(&mut reader)?;
        let _overhang = read_u64_le(&mut reader)?;
        let nodes = count + km_count + abundant;
        dlist_width(&mut reader, header.file_end, dlist, nodes, &mut width)?;
        let mut index = Self {
            k,
            g,
            unitigs,
            km_unitigs,
            unitig_minimizers,
            km_minimizers,
            mphf: mphf.clone(),
        };
        let mut keys = Vec::new();
        index.for_each_unitig_minimizer(|_, _, gmer| keys.extend(encode_minimizer_rep(gmer)));
        settle_hash(&mut mphf, width, &keys)?;
        index.mphf = mphf;
        Ok(index)
    }

    /// Call `visit` with the unitig, position and bases of every minimizer.
    pub fn for_each_unitig_minimizer(&self, mut visit: impl FnMut(usize, usize, &[u8])) {
        let (mut id, mut start) = (0, 0);
        for (part, numbers) in self.unitig_minimizers.iter().enumerate() {
            for &number in numbers {
                let number = (part << 32) + number as usize;
                while let Some(gmers) = self
                    .unitigs
                    .get(id)
                    .map(|s| (s.len() + 1).saturating_sub(self.g))
                    && number >= start + gmers
                {
                    start += gmers;
                    id += 1;
                }
                let at = number.saturating_sub(start);
                if let Some(gmer) = self.unitigs.get(id).and_then(|s| s.get(at..at + self.g)) {
                    visit(id, at, gmer);
                }
            }
        }
    }

    /// Bytes of a k-mer or minimizer record: 8 or 16.
    pub fn record_bytes(&self) -> u64 {
        self.mphf.key_width().bytes()
    }
}

/// Bytes of a k-mer or minimizer record of an index: 8, or 16 if a kallisto
/// compiled for k-mers longer than 31 wrote it.
pub fn record_bytes(path: &Path) -> Result<u64> {
    let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let survey = Survey::read(&mut reader)?;
    let width = match survey.width {
        Some(width) => width,
        None if survey.k > 32 => {
            return Err(damaged("no k-mer shows the width of its records"));
        }
        None => {
            let graph_end = layout::read_header(&mut reader)?.graph_end;
            reader.seek(SeekFrom::Start(graph_end))?;
            let size = read_u64_le(&mut reader)?;
            let mut mphf = BooPhf::load_section(&mut reader, size, &mut None)?;
            unshown_width(path, &mut mphf)?
        }
    };
    Ok(width.bytes())
}

/// The width of an index without records that show it, from its hash function.
/// kallistors writes large ones, but only small ones are known from kallisto.
pub(crate) fn unshown_width(path: &Path, mphf: &mut BooPhf) -> Result<RecordWidth> {
    const SMALL: u64 = 1 << 14;
    const GMERS: usize = 1 << 16;
    let mut reader = BufReader::with_capacity(1 << 20, File::open(path)?);
    let header = layout::read_header(&mut reader)?;
    let unitigs = read_u64_le(&mut reader)?;
    if unitigs <= SMALL {
        return MinimizerIndex::load(path).map(|index| index.mphf.key_width());
    }
    let (mut data, mut gmers) = (Vec::new(), Vec::new());
    for _ in 0..unitigs {
        let len = read_u64_le(&mut reader)?;
        read_bytes(&mut reader, len.div_ceil(4), &mut data)?;
        let bases = unpack(&data, len as usize);
        gmers.extend(bases.windows(header.g).filter_map(encode_minimizer_rep));
        if gmers.len() >= GMERS {
            break;
        }
    }
    Ok(vote_on_hash(mphf, &gmers))
}

/// Bases of a unitig, four in a byte with the first in its lowest bits.
fn unpack(data: &[u8], len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| b"ACGT"[usize::from(data[i / 4] >> (i % 4 * 2) & 3)])
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_functions_show_their_width() {
        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/record_width");
        for (name, bytes) in [("plain", 8), ("plain", 16), ("repeats", 8), ("repeats", 16)] {
            let path = fixtures.join(format!("{name}.{bytes}.fixture"));
            assert_eq!(record_bytes(&path).unwrap(), bytes);
            let mut index = MinimizerIndex::load(&path).unwrap();
            assert_eq!(index.record_bytes(), bytes);
            let gmers: Vec<_> = index
                .unitigs
                .iter()
                .flat_map(|unitig| unitig.windows(index.g))
                .filter_map(encode_minimizer_rep)
                .collect();
            assert_eq!(vote_on_hash(&mut index.mphf, &gmers).bytes(), bytes);
        }
    }
}
