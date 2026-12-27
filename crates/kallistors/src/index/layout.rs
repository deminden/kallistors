//! Where the parts of an index file lie, and how wide its records are.
//!
//! kallisto stores k-mers and minimizers in records of 8 bytes, or 16 when it
//! was compiled for k-mers longer than 31, as Bioconda's 0.51.1 and 0.52.0 are.
//! Such a build also hashes all 16 bytes of a minimizer. The file does not say
//! which build wrote it, but several parts only fit one width: each is checked,
//! and all must agree.

use std::io::{BufReader, Read, Seek, SeekFrom};

use super::bifrost::{BooPhf, read_bitcontainer};
use super::binary::{read_i32_le, read_u32_le, read_u64_le};
use crate::{Error, Result};

const INDEX_VERSION: u64 = 13;
/// Upper half of the word between a graph and its minimizers.
const MINIMIZERS_MARK: u64 = 0x267c_3d5d;
/// Widths that compilations of kallisto can have.
const WIDTHS: [u64; 4] = [8, 16, 24, 32];
/// Position word of a minimizer that is too frequent to list.
const FREQUENT: u64 = 0xffff_ffff_0000_0000;
const OVERCROWDED: u64 = 0x8000_0000;

/// Bytes of a k-mer or minimizer record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RecordWidth {
    Eight,
    Sixteen,
}

impl RecordWidth {
    fn new(bytes: u64) -> Result<Self> {
        match bytes {
            8 => Ok(Self::Eight),
            16 => Ok(Self::Sixteen),
            _ => Err(Error::UnsupportedFeature(format!(
                "this index has k-mer records of {bytes} bytes, from a kallisto compiled for \
                 k-mers longer than 63; rebuild it with `kallistors index` or with kallisto's \
                 own release"
            ))),
        }
    }

    pub(crate) const fn bytes(self) -> u64 {
        match self {
            Self::Eight => 8,
            Self::Sixteen => 16,
        }
    }

    /// Read a record of up to 32 bases; the second word of a wide one is empty.
    pub(crate) fn read<R: Read>(self, reader: &mut R) -> Result<u64> {
        let word = read_u64_le(reader)?;
        if self == Self::Sixteen && read_u64_le(reader)? != 0 {
            return Err(damaged("a k-mer is longer than k"));
        }
        Ok(word)
    }
}

pub(crate) fn damaged(what: &str) -> Error {
    Error::InvalidFormat(format!("damaged index: {what}"))
}

/// Note the width that a part of the index shows.
fn agree(known: &mut Option<RecordWidth>, bytes: u64) -> Result<()> {
    let found = RecordWidth::new(bytes)?;
    if known.is_some_and(|known| known != found) {
        return Err(damaged("its k-mer records differ in width"));
    }
    *known = Some(found);
    Ok(())
}

/// A stored count as a size, if records of at least `each` bytes fit in `left`.
pub(crate) fn fits(count: u64, each: u64, left: u64, what: &str) -> Result<usize> {
    if count.checked_mul(each).is_none_or(|bytes| bytes > left) {
        return Err(damaged(&format!("{count} {what} do not fit in the file")));
    }
    usize::try_from(count).map_err(|_| damaged(what))
}

/// Read `len` bytes without trusting `len` for more memory than there is data.
pub(crate) fn read_bytes<R: Read>(reader: &mut R, len: u64, buffer: &mut Vec<u8>) -> Result<()> {
    const TRUSTED: usize = 1 << 20;
    let len = usize::try_from(len).map_err(|_| damaged("record size"))?;
    buffer.clear();
    while buffer.len() < len {
        let start = buffer.len();
        buffer.resize(len.min(start.max(TRUSTED) * 2), 0);
        reader.read_exact(&mut buffer[start..])?;
    }
    Ok(())
}

pub(crate) struct Header {
    pub(crate) version: u64,
    pub(crate) graph_end: u64,
    pub(crate) file_end: u64,
    pub(crate) k: usize,
    pub(crate) g: usize,
}

/// Read up to the number of unitigs.
pub(crate) fn read_header<R: Read + Seek>(reader: &mut R) -> Result<Header> {
    let file_end = reader.seek(SeekFrom::End(0))?;
    reader.seek(SeekFrom::Start(0))?;
    let version = read_u64_le(reader)?;
    if version != INDEX_VERSION {
        return Err(Error::UnsupportedFeature(format!(
            "unsupported index version {version}"
        )));
    }
    let graph_size = read_u64_le(reader)?;
    let graph_end = reader
        .stream_position()?
        .checked_add(graph_size)
        .filter(|&end| end <= file_end)
        .ok_or_else(|| damaged("its graph ends after the file"))?;
    let _format = read_u64_le(reader)?;
    let (k, g) = (read_i32_le(reader)?, read_i32_le(reader)?);
    if k <= 0 || g <= 0 || g > k {
        return Err(Error::InvalidFormat("invalid k/g".into()));
    }
    Ok(Header {
        version,
        graph_end,
        file_end,
        k: k as usize,
        g: g as usize,
    })
}

/// The width shown by the k-mers of the graph: only with the right one are
/// they followed by the mark and the same three counts again. `None` if there
/// are no k-mers. The reader is at the number of one-k-mer unitigs, and stays.
pub(crate) fn graph_width<R: Read + Seek>(
    reader: &mut R,
    graph_end: u64,
    unitigs: u64,
) -> Result<Option<RecordWidth>> {
    let start = reader.stream_position()?;
    let km = read_u64_le(reader)?;
    let mut found = None;
    for bytes in WIDTHS {
        // Four words follow the k-mers, and the number of abundant ones.
        let at = |from: u64, count: u64| {
            let end = from.checked_add(count.checked_mul(bytes)?)?;
            (end.checked_add(40)? <= graph_end).then_some(end)
        };
        let Some(after) = at(start + 8, km) else {
            break;
        };
        reader.seek(SeekFrom::Start(after))?;
        let abundant = read_u64_le(reader)?;
        let Some(after) = at(after + 8, abundant) else {
            continue;
        };
        reader.seek(SeekFrom::Start(after))?;
        let mark = read_u64_le(reader)?;
        let _checksum = read_u64_le(reader)?;
        let counts = [
            read_u64_le(reader)?,
            read_u64_le(reader)?,
            read_u64_le(reader)?,
        ];
        if mark >> 32 == MINIMIZERS_MARK && counts == [unitigs, km, abundant] {
            found = Some((bytes, km + abundant));
            break;
        }
    }
    reader.seek(SeekFrom::Start(start))?;
    match found {
        Some((_, 0)) => Ok(None),
        Some((bytes, _)) => RecordWidth::new(bytes).map(Some),
        None => Err(damaged("no minimizers after its graph")),
    }
}

/// Skip the unitigs; returns their number and that of their k-mers.
fn skip_unitigs<R: Read + Seek>(reader: &mut BufReader<R>, header: &Header) -> Result<(u64, u64)> {
    let unitigs = read_u64_le(reader)?;
    let mut left = header.graph_end.saturating_sub(reader.stream_position()?);
    let mut kmers = 0u64;
    for _ in 0..unitigs {
        let len = read_u64_le(reader)?;
        left = left
            .checked_sub(8)
            .and_then(|left| left.checked_sub(len.div_ceil(4)))
            .ok_or_else(|| damaged("a unitig ends after the graph"))?;
        reader.seek_relative(len.div_ceil(4) as i64)?;
        kmers += (len + 1).saturating_sub(header.k as u64);
    }
    Ok((unitigs, kmers))
}

/// Read the last part of the graph: minimizers with a position of their own or
/// too many of them. They end where the graph does.
pub(crate) fn read_special_minimizers<R: Read + Seek>(
    reader: &mut R,
    graph_end: u64,
    width: &mut Option<RecordWidth>,
) -> Result<Vec<(u64, u64)>> {
    let left = |reader: &mut R| -> Result<u64> {
        graph_end
            .checked_sub(reader.stream_position()?)
            .ok_or_else(|| damaged("its minimizers end after the graph"))
    };
    let stored = read_u64_le(reader)?;
    let count = fits(stored, 8, left(reader)?, "minimizers")?;
    let parts = (count >> 32) + 1;
    let mut flags = vec![0u8; count];
    for flag in [1, 2] {
        for _ in 0..parts {
            let room = left(reader)?;
            for id in read_bitcontainer(reader, room)? {
                *flags
                    .get_mut(id as usize)
                    .ok_or_else(|| damaged("minimizer number"))? |= flag;
            }
        }
    }
    if count == 0 {
        return Ok(Vec::new());
    }
    // Frequent minimizers have a count of four bytes or nothing.
    let positions: u64 = flags.iter().map(|flag| [8, 4, 0, 4][*flag as usize]).sum();
    let records = left(reader)?
        .checked_sub(positions)
        .filter(|records| records.is_multiple_of(stored))
        .ok_or_else(|| damaged("its minimizers do not end with the graph"))?;
    agree(width, records / stored)?;
    let width = width.expect("just found");
    flags
        .into_iter()
        .map(|flag| {
            let minimizer = width.read(reader)?;
            let crowded = if flag & 2 != 0 { OVERCROWDED } else { 0 };
            let position = match flag {
                0 => read_u64_le(reader)?,
                2 => FREQUENT | crowded,
                _ => FREQUENT | crowded | u64::from(read_u32_le(reader)?),
            };
            Ok((minimizer, position))
        })
        .collect()
}

/// Entries of the hash function's last level, which end where it does.
pub(crate) fn final_entries_width(
    count: u64,
    left: u64,
    width: &mut Option<RecordWidth>,
) -> Result<()> {
    if count == 0 {
        return Ok(());
    }
    let record = (left / count)
        .checked_sub(8)
        .filter(|_| left.is_multiple_of(count))
        .ok_or_else(|| damaged("the size of its hash function"))?;
    agree(width, record)
}

/// Check the width with the D-list, which the number of nodes follows. The
/// reader is at the first record, and stays.
pub(crate) fn dlist_width<R: Read + Seek>(
    reader: &mut R,
    file_end: u64,
    records: u64,
    nodes: u64,
    width: &mut Option<RecordWidth>,
) -> Result<()> {
    let start = reader.stream_position()?;
    for bytes in WIDTHS {
        let after = records
            .checked_mul(bytes)
            .and_then(|size| start.checked_add(size))
            .filter(|&after| after.saturating_add(8) <= file_end);
        let Some(after) = after else {
            break;
        };
        reader.seek(SeekFrom::Start(after))?;
        if read_u64_le(reader)? == nodes {
            reader.seek(SeekFrom::Start(start))?;
            return if records == 0 {
                Ok(())
            } else {
                agree(width, bytes)
            };
        }
    }
    Err(damaged("unitig and node counts mismatch"))
}

/// Sizes of an index, read without its contents.
pub(crate) struct Survey {
    pub(crate) version: u64,
    pub(crate) k: usize,
    pub(crate) g: usize,
    pub(crate) unitigs: u64,
    pub(crate) km_unitigs: u64,
    pub(crate) abundant: u64,
    /// K-mers of the graph.
    pub(crate) kmers: u64,
    /// Offset of the number of one-k-mer unitigs.
    pub(crate) km_start: u64,
    /// Offset of the number of nodes.
    pub(crate) nodes_start: u64,
    pub(crate) file_end: u64,
    pub(crate) dlist: u64,
    /// `None` if no k-mer or D-list record shows it.
    pub(crate) width: Option<RecordWidth>,
}

impl Survey {
    /// Leaves the reader at the first node.
    pub(crate) fn read<R: Read + Seek>(reader: &mut BufReader<R>) -> Result<Self> {
        let header = read_header(reader)?;
        let (unitigs, unitig_kmers) = skip_unitigs(reader, &header)?;
        let km_start = reader.stream_position()?;
        let mut width = graph_width(reader, header.graph_end, unitigs)?;
        let bytes = width.map_or(8, RecordWidth::bytes);
        let km_unitigs = read_u64_le(reader)?;
        reader.seek(SeekFrom::Start(km_start + 8 + km_unitigs * bytes))?;
        let abundant = read_u64_le(reader)?;
        let nodes = unitigs + km_unitigs + abundant;
        reader.seek(SeekFrom::Start(header.graph_end))?;
        let hash_size = read_u64_le(reader)?;
        let after = (header.graph_end + 8)
            .checked_add(hash_size)
            .filter(|&after| after <= header.file_end)
            .ok_or_else(|| damaged("its hash function ends after the file"))?;
        reader.seek(SeekFrom::Start(after))?;
        let dlist = read_u64_le(reader)?;
        let _overhang = read_u64_le(reader)?;
        dlist_width(reader, header.file_end, dlist, nodes, &mut width)?;
        let bytes = width.map_or(8, RecordWidth::bytes);
        let nodes_start = after + 16 + dlist * bytes;
        reader.seek(SeekFrom::Start(nodes_start + 8))?;
        Ok(Self {
            version: header.version,
            k: header.k,
            g: header.g,
            unitigs,
            km_unitigs,
            abundant,
            kmers: unitig_kmers + km_unitigs + abundant,
            km_start,
            nodes_start,
            file_end: header.file_end,
            dlist,
            width,
        })
    }

    pub(crate) fn nodes(&self) -> u64 {
        self.unitigs + self.km_unitigs + self.abundant
    }
}

/// Choose the hash of `mphf` with minimizers that it was built from. All have a
/// place under the right hash, while the other loses about one in six.
/// `minimizers` are all of a small index and a sample of a large one, so in
/// the rare case that both hashes fit, no read can tell them apart.
pub(crate) fn settle_hash(
    mphf: &mut BooPhf,
    known: Option<RecordWidth>,
    minimizers: &[[u8; 8]],
) -> Result<RecordWidth> {
    let candidates = match known {
        Some(width) => vec![width],
        None => vec![RecordWidth::Eight, RecordWidth::Sixteen],
    };
    for width in candidates {
        mphf.set_key_width(width);
        if minimizers.iter().all(|key| mphf.lookup(key).is_some()) {
            return Ok(width);
        }
    }
    Err(damaged("its hash function does not fit its minimizers"))
}

/// The width whose hash finds more g-mers of a graph. Under the right one all
/// minimizers are among them, about a quarter; other g-mers are found by chance
/// with either. That is only clear for many g-mers.
pub(crate) fn vote_on_hash(mphf: &mut BooPhf, gmers: &[[u8; 8]]) -> RecordWidth {
    let mut found = |width| {
        mphf.set_key_width(width);
        let found = gmers.iter().filter(|key| mphf.lookup(key).is_some());
        found.count()
    };
    if found(RecordWidth::Sixteen) > found(RecordWidth::Eight) {
        RecordWidth::Sixteen
    } else {
        RecordWidth::Eight
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// Counts and k-mers of a graph as they are followed by its minimizers.
    fn graph(width: usize, km: u64, abundant: u64) -> Vec<u8> {
        let mut bytes = Vec::new();
        for count in [km, abundant] {
            bytes.extend(count.to_le_bytes());
            for id in 1..=count {
                bytes.extend((id << 40).to_le_bytes());
                bytes.resize(bytes.len() + width - 8, 0);
            }
        }
        for word in [MINIMIZERS_MARK << 32 | 2, 77, 5, km, abundant, 9] {
            bytes.extend(word.to_le_bytes());
        }
        bytes
    }

    #[test]
    fn kmers_of_a_graph_show_their_width() {
        let width = |bytes: &[u8]| {
            let mut reader = Cursor::new(bytes);
            let width = graph_width(&mut reader, bytes.len() as u64, 5);
            width.inspect(|_| assert_eq!(reader.position(), 0))
        };
        for (km, abundant) in [(1, 0), (0, 1), (2, 0), (7, 3), (0, 40)] {
            let eight = width(&graph(8, km, abundant)).unwrap();
            assert_eq!(eight, Some(RecordWidth::Eight));
            let sixteen = width(&graph(16, km, abundant)).unwrap();
            assert_eq!(sixteen, Some(RecordWidth::Sixteen));
            for bytes in [24, 32] {
                let error = width(&graph(bytes, km, abundant)).unwrap_err();
                assert!(matches!(error, Error::UnsupportedFeature(_)), "{error}");
                assert!(error.to_string().contains(&format!("{bytes} bytes")));
            }
            let mut damaged = graph(16, km, abundant);
            let at = damaged.len() - 32;
            damaged[at] ^= 1;
            assert!(width(&damaged).is_err());
        }
        assert_eq!(width(&graph(16, 0, 0)).unwrap(), None);
        assert!(width(&graph(8, 1, 1)[..20]).is_err());
    }

    #[test]
    fn parts_of_different_widths_are_damage() {
        let mut width = None;
        final_entries_width(3, 72, &mut width).unwrap();
        assert_eq!(width, Some(RecordWidth::Sixteen));
        assert!(final_entries_width(3, 48, &mut width).is_err());
        assert!(final_entries_width(3, 71, &mut None).is_err());

        let mut bytes = vec![1; 32];
        bytes.extend(6u64.to_le_bytes());
        let end = bytes.len() as u64;
        let check = |records, nodes, mut width| {
            let mut reader = Cursor::new(&bytes);
            dlist_width(&mut reader, end, records, nodes, &mut width)
        };
        check(2, 6, width).unwrap();
        assert!(check(2, 6, Some(RecordWidth::Eight)).is_err());
        assert!(check(2, 7, None).is_err());
        assert!(check(u64::MAX, 6, None).is_err());
    }

    #[test]
    fn sizes_are_not_trusted() {
        assert_eq!(fits(4, 8, 32, "words").unwrap(), 4);
        assert!(fits(5, 8, 32, "words").is_err());
        assert!(fits(u64::MAX, 8, u64::MAX, "words").is_err());
        let mut buffer = Vec::new();
        let data = vec![7; 5 << 20];
        read_bytes(&mut data.as_slice(), data.len() as u64, &mut buffer).unwrap();
        assert_eq!(buffer, data);
        assert!(read_bytes(&mut data.as_slice(), 1 << 60, &mut buffer).is_err());
        assert!(buffer.capacity() <= 4 * data.len());
    }
}
