//! What a class file has and where: sections, the directory of them, and the
//! trailer that tells where the directory is.
//!
//! The directory is the last thing in a file, followed by its trailer. An
//! addition leaves everything that is there as it is and writes a new
//! directory after its sections. If it is interrupted, the file still has the
//! previous directory, and is read as it was before.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

use super::bytes::{Bytes, checksum, damaged, put, put_text};
use super::lists::BLOCK;
use super::reference::Identity;
use crate::Result;

pub(super) const MAGIC: [u8; 8] = *b"KALLCLS1";
/// Offset, length and checksum of the directory, and the magic number.
const TRAILER: usize = 32;

/// A part of the file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Section {
    pub(super) offset: u64,
    pub(super) len: u64,
    pub(super) sum: u64,
}

impl Section {
    fn write(&self, out: &mut Vec<u8>) {
        put(out, self.offset);
        put(out, self.len);
        out.extend(self.sum.to_le_bytes());
    }

    fn read(bytes: &mut Bytes<'_>) -> Result<Self> {
        Ok(Self {
            offset: bytes.number()?,
            len: bytes.number()?,
            sum: u64::from_le_bytes(bytes.array()?),
        })
    }
}

/// Lists whose numbers follow each other.
#[derive(Debug, Clone)]
pub(super) struct Segment {
    /// Number of the first list.
    pub(super) first: u32,
    pub(super) count: u32,
    pub(super) blocks: Vec<Section>,
}

#[derive(Debug, Clone)]
pub(super) struct Directory {
    pub(super) identity: Identity,
    /// Names and lengths of the transcripts, unless the index has to give them.
    pub(super) reference: Option<Section>,
    /// Number of lists in the dictionary and a hash that identifies it.
    pub(super) dictionary: Option<(u32, u64)>,
    pub(super) segments: Vec<Segment>,
    /// Lists in the dictionary and in this file.
    pub(super) classes: u32,
    pub(super) samples: Vec<(String, Section)>,
}

impl Directory {
    /// The bytes of the directory.
    pub(super) fn write(&self) -> Vec<u8> {
        let mut out = Vec::new();
        self.identity.write(&mut out);
        out.push(u8::from(self.reference.is_some()));
        self.reference.iter().for_each(|s| s.write(&mut out));
        out.push(u8::from(self.dictionary.is_some()));
        if let Some((count, hash)) = self.dictionary {
            put(&mut out, count.into());
            out.extend(hash.to_le_bytes());
        }
        put(&mut out, self.segments.len() as u64);
        for segment in &self.segments {
            put(&mut out, segment.count.into());
            segment.blocks.iter().for_each(|s| s.write(&mut out));
        }
        put(&mut out, self.samples.len() as u64);
        for (name, section) in &self.samples {
            put_text(&mut out, name);
            section.write(&mut out);
        }
        out
    }

    pub(super) fn read(bytes: &[u8]) -> Result<Self> {
        let mut bytes = Bytes(bytes);
        let identity = Identity::read(&mut bytes)?;
        let present = |bytes: &mut Bytes<'_>| match bytes.array()? {
            [0] => Ok(false),
            [1] => Ok(true),
            _ => Err(damaged("directory")),
        };
        let small = |value: u64| u32::try_from(value).map_err(|_| damaged("directory"));
        let reference = if present(&mut bytes)? {
            Some(Section::read(&mut bytes)?)
        } else {
            None
        };
        let dictionary = if present(&mut bytes)? {
            Some((small(bytes.number()?)?, u64::from_le_bytes(bytes.array()?)))
        } else {
            None
        };
        let mut classes = dictionary.map_or(0, |(count, _)| count);
        let mut segments = Vec::new();
        for _ in 0..bytes.count()? {
            let count = small(bytes.number()?)?;
            let blocks = (0..count.div_ceil(BLOCK as u32))
                .map(|_| Section::read(&mut bytes))
                .collect::<Result<_>>()?;
            segments.push(Segment {
                first: classes,
                count,
                blocks,
            });
            classes = classes
                .checked_add(count)
                .ok_or_else(|| damaged("directory"))?;
        }
        let samples = (0..bytes.count()?)
            .map(|_| Ok((bytes.text()?, Section::read(&mut bytes)?)))
            .collect::<Result<_>>()?;
        Ok(Self {
            identity,
            reference,
            dictionary,
            segments,
            classes,
            samples,
        })
    }
}

/// The trailer for a directory.
pub(super) fn trailer(directory: &Section) -> Vec<u8> {
    let mut trailer = Vec::with_capacity(TRAILER);
    for word in [directory.offset, directory.len, directory.sum] {
        trailer.extend(word.to_le_bytes());
    }
    trailer.extend(MAGIC);
    trailer
}

/// The last whole directory, and where its trailer ends.
pub(super) fn find(file: &mut File) -> Result<(Directory, u64)> {
    let mut end = file.seek(SeekFrom::End(0))?;
    loop {
        if let Some(directory) = read_directory(file, end)? {
            return Ok((Directory::read(&directory)?, end));
        }
        // An addition was interrupted: look for the previous trailer.
        end = previous_trailer(file, end)?
            .ok_or_else(|| damaged("it has no directory, writing it was interrupted"))?;
    }
}

/// The directory whose trailer ends at `end`, if there is one.
fn read_directory(file: &mut File, end: u64) -> Result<Option<Vec<u8>>> {
    let Some(start) = end.checked_sub(TRAILER as u64) else {
        return Ok(None);
    };
    let mut trailer = [0; TRAILER];
    file.seek(SeekFrom::Start(start))?;
    file.read_exact(&mut trailer)?;
    let words = trailer.as_chunks::<8>().0;
    let [offset, len, sum] = [0, 1, 2].map(|at| u64::from_le_bytes(words[at]));
    if words[3] != MAGIC || offset.checked_add(len) != Some(start) {
        return Ok(None);
    }
    let mut directory = vec![0; len as usize];
    file.seek(SeekFrom::Start(offset))?;
    file.read_exact(&mut directory)?;
    Ok((checksum(&directory) == sum).then_some(directory))
}

/// The last place before `end` where a trailer could end.
fn previous_trailer(file: &mut File, end: u64) -> Result<Option<u64>> {
    const STEP: u64 = 1 << 20;
    // A magic number that ends at `end` was looked at already.
    let mut to = end.saturating_sub(1);
    let mut bytes = Vec::new();
    while to > MAGIC.len() as u64 {
        let from = to.saturating_sub(STEP);
        bytes.resize((to - from) as usize, 0);
        file.seek(SeekFrom::Start(from))?;
        file.read_exact(&mut bytes)?;
        if let Some(at) = memchr::memmem::rfind(&bytes, &MAGIC) {
            let found = from + (at + MAGIC.len()) as u64;
            return Ok((found >= TRAILER as u64).then_some(found));
        }
        if from == 0 {
            break;
        }
        // It can lie across two steps.
        to = from + MAGIC.len() as u64 - 1;
    }
    Ok(None)
}
