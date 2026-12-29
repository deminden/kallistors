//! The container: sections of lists and samples, and a directory of them.
//! See `directory` for how additions are made.

use std::collections::HashMap;
use std::fs::File;
use std::io::{ErrorKind, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use rayon::prelude::*;

use super::bytes::{Bytes, checksum, damaged, put};
use super::directory::{self, Directory, MAGIC, Section, Segment};
use super::lists::{self, BLOCK, Lists};
use super::reference::{Identity, Reference};
use super::sample::{self, ClassCounts, Numbered, SampleInfo, StrandCounts};
use crate::pseudoalign::StrandSpecific;
use crate::{Error, Result};

/// A file of classes and samples. It is read as asked for: opening it reads
/// its directory only.
#[derive(Debug)]
pub struct ClassFile {
    path: PathBuf,
    file: Mutex<File>,
    directory: Directory,
    /// Place of each sample in the directory.
    places: HashMap<String, usize>,
    /// Where the trailer of `directory` ends.
    end: u64,
}

impl ClassFile {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|_| Error::MissingFile(path.to_path_buf()))?;
        Self::from_file(path, file)
    }

    /// Open a file to add to it. Only one process can do so at a time.
    pub(super) fn open_to_add(path: &Path) -> Result<Self> {
        let file = File::options()
            .read(true)
            .write(true)
            .open(path)
            .map_err(|_| Error::MissingFile(path.to_path_buf()))?;
        lock(path, &file)?;
        Self::from_file(path, file)
    }

    /// Start a new file at `path`, in place of any there.
    pub(super) fn create(
        path: &Path,
        reference: &Reference,
        keep_reference: bool,
        dictionary: Option<&ClassFile>,
    ) -> Result<Self> {
        let identity = reference.identity();
        if let Some(dictionary) = dictionary {
            identity.check(&dictionary.directory.identity, "the dictionary")?;
        }
        let file = File::options()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(path)?;
        lock(path, &file)?;
        file.set_len(0)?;
        let dictionary = dictionary.map(ClassFile::as_dictionary).transpose()?;
        let mut new = Self {
            path: path.to_path_buf(),
            file: Mutex::new(file),
            directory: Directory {
                identity,
                reference: None,
                dictionary,
                segments: Vec::new(),
                classes: dictionary.map_or(0, |(count, _)| count),
                samples: Vec::new(),
            },
            places: HashMap::new(),
            end: MAGIC.len() as u64,
        };
        new.file().write_all(&MAGIC)?;
        if keep_reference {
            let mut bytes = Vec::new();
            reference.write(&mut bytes)?;
            new.directory.reference = Some(new.add(&bytes)?);
        }
        Ok(new)
    }

    fn from_file(path: &Path, mut file: File) -> Result<Self> {
        let about = |error| match error {
            Error::InvalidFormat(what) => {
                Error::InvalidFormat(format!("{}: {what}", path.display()))
            }
            other => other,
        };
        let mut magic = [0; MAGIC.len()];
        let read = file.read_exact(&mut magic);
        if let Err(error) = &read
            && error.kind() != ErrorKind::UnexpectedEof
        {
            // On Windows, another process that adds to the file.
            let path = path.display();
            return Err(Error::Io(std::io::Error::new(
                error.kind(),
                format!("could not read {path}: {error}"),
            )));
        }
        if read.is_err() || magic != MAGIC {
            return Err(about(Error::InvalidFormat(
                "not a class file of this version".into(),
            )));
        }
        let (directory, end) = directory::find(&mut file).map_err(about)?;
        let places = directory.samples.iter().enumerate();
        Ok(Self {
            path: path.to_path_buf(),
            file: Mutex::new(file),
            places: places.map(|(at, (name, _))| (name.clone(), at)).collect(),
            directory,
            end,
        })
    }

    fn file(&mut self) -> &mut File {
        self.file.get_mut().expect("class file")
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Names of the samples, in the order in which they were added.
    pub fn sample_names(&self) -> impl ExactSizeIterator<Item = &str> {
        self.directory.samples.iter().map(|(name, _)| name.as_str())
    }

    /// Number of lists in this file, without those of its dictionary.
    pub fn own_classes(&self) -> usize {
        let segments = self.directory.segments.iter();
        segments.map(|segment| segment.count as usize).sum()
    }

    /// Number of lists in the dictionary that this file needs, if any.
    pub fn dictionary_classes(&self) -> Option<usize> {
        self.directory.dictionary.map(|(count, _)| count as usize)
    }

    /// What identifies the dictionary that this file needs, if any.
    pub(super) fn dictionary(&self) -> Option<(u32, u64)> {
        self.directory.dictionary
    }

    pub fn transcripts(&self) -> usize {
        self.directory.identity.transcripts as usize
    }

    /// The transcripts, if this file has their names and lengths.
    pub fn reference(&self) -> Result<Option<Reference>> {
        let section = self.directory.reference.as_ref();
        section
            .map(|section| Reference::read(&self.read(section)?, &self.directory.identity))
            .transpose()
    }

    /// Check that the classes are those of this index's transcripts.
    pub fn check_reference(&self, reference: &Reference) -> Result<()> {
        let what = self.path.display().to_string();
        reference.identity().check(&self.directory.identity, &what)
    }

    pub(super) fn identity(&self) -> &Identity {
        &self.directory.identity
    }

    /// Number of all classes, and a hash that identifies the lists.
    fn as_dictionary(&self) -> Result<(u32, u64)> {
        if self.directory.dictionary.is_some() {
            return Err(Error::InvalidFormat(format!(
                "{} cannot be a dictionary, it needs one itself",
                self.path.display()
            )));
        }
        let mut bytes = Vec::new();
        for segment in &self.directory.segments {
            put(&mut bytes, segment.count.into());
            segment
                .blocks
                .iter()
                .for_each(|b| bytes.extend(b.sum.to_le_bytes()));
        }
        Ok((self.directory.classes, checksum(&bytes)))
    }

    /// Check that `dictionary` is the one that this file needs. One that is
    /// not needed is ignored.
    pub(super) fn needed<'a>(
        &self,
        dictionary: Option<&'a ClassFile>,
    ) -> Result<Option<&'a ClassFile>> {
        let Some(needed) = self.directory.dictionary else {
            return Ok(None);
        };
        let problem = match dictionary {
            Some(dictionary) if dictionary.as_dictionary()? == needed => {
                return Ok(Some(dictionary));
            }
            Some(other) => format!("{} is not its dictionary", other.path.display()),
            None => format!("it needs a dictionary of {} classes", needed.0),
        };
        let path = self.path.display();
        Err(Error::InvalidFormat(format!("{path}: {problem}")))
    }

    pub fn info(&self, sample: &str) -> Result<SampleInfo> {
        let bytes = self.read(self.section(sample)?)?;
        sample::read_info(&mut Bytes(&bytes)).map(|(info, _)| info)
    }

    fn section(&self, sample: &str) -> Result<&Section> {
        let place = self.places.get(sample);
        place
            .map(|&at| &self.directory.samples[at].1)
            .ok_or_else(|| {
                let path = self.path.display();
                Error::InvalidFormat(format!("{path} has no sample {sample:?}"))
            })
    }

    pub(super) fn numbered(&self, sample: &str) -> Result<(SampleInfo, Numbered)> {
        sample::read(&self.read(self.section(sample)?)?, self.directory.classes)
    }

    /// Read a sample. `dictionary` is the one that the file was made with.
    /// Uses the current thread pool.
    pub fn sample(
        &self,
        name: &str,
        dictionary: Option<&ClassFile>,
    ) -> Result<(SampleInfo, ClassCounts)> {
        let dictionary = self.needed(dictionary)?;
        let (info, numbered) = self.numbered(name)?;
        let known = dictionary.map_or(0, |d| d.directory.classes);
        let split = numbered.ids.partition_point(|&id| id < known);
        let (shared, own) = numbered.ids.split_at(split);
        let mut classes = match dictionary {
            Some(dictionary) => dictionary.lists_of(shared)?,
            None => Vec::new(),
        };
        classes.extend(self.lists_of(own)?);
        let counts = |mut columns: Vec<Vec<u32>>, own: Option<StrandSpecific>| {
            if columns.len() == 1 {
                return (columns.swap_remove(0), None);
            }
            let mut columns = columns.into_iter();
            let mut next = || columns.next().expect("three columns");
            let strands = StrandCounts {
                unstranded: next(),
                forward: next(),
                reverse: next(),
            };
            (strands.of(own).to_vec(), Some(strands))
        };
        let (counts, strands) = counts(numbered.columns, info.strand);
        Ok((
            info,
            ClassCounts {
                classes,
                counts,
                strands,
            },
        ))
    }

    /// The lists with the given rising numbers, all of them in this file.
    fn lists_of(&self, ids: &[u32]) -> Result<Vec<Vec<u32>>> {
        let blocks = self.blocks();
        let parts: Vec<Vec<Vec<u32>>> = blocks
            .into_par_iter()
            .map_init(lists::Reader::default, |reader, block| {
                let start = ids.partition_point(|&id| id < block.first);
                let end = ids.partition_point(|&id| id < block.first + block.count);
                if start == end {
                    return Ok(Vec::new());
                }
                self.read_block(&block, reader)?;
                let list = |&id: &u32| reader.lists.get((id - block.first) as usize).to_vec();
                Ok(ids[start..end].iter().map(list).collect())
            })
            .collect::<Result<_>>()?;
        Ok(parts.into_iter().flatten().collect())
    }

    /// Call `visit` with blocks of lists in this file and the number of their
    /// first list, in any order and from all threads of the pool. Blocks for
    /// whose numbers `wanted` is false are not read.
    pub(super) fn each_block(
        &self,
        wanted: impl Fn(Range<usize>) -> bool,
        visit: impl Fn(u32, &Lists) + Sync,
    ) -> Result<()> {
        let mut blocks = self.blocks();
        blocks.retain(|block| wanted(block.first as usize..(block.first + block.count) as usize));
        blocks
            .into_par_iter()
            .try_for_each_init(lists::Reader::default, |reader, block| {
                self.read_block(&block, reader)?;
                visit(block.first, &reader.lists);
                Ok(())
            })
    }

    fn blocks(&self) -> Vec<Block> {
        let segments = self.directory.segments.iter();
        let blocks = segments.flat_map(|segment| {
            segment.blocks.iter().enumerate().map(|(at, &section)| {
                let before = (at * BLOCK) as u32;
                Block {
                    first: segment.first + before,
                    count: (segment.count - before).min(BLOCK as u32),
                    section,
                }
            })
        });
        blocks.collect()
    }

    fn read_block(&self, block: &Block, reader: &mut lists::Reader) -> Result<()> {
        let bytes = self.read(&block.section)?;
        reader.read(
            &bytes,
            block.count as usize,
            self.directory.identity.transcripts,
        )
    }

    fn read(&self, section: &Section) -> Result<Vec<u8>> {
        let inside = section.offset.checked_add(section.len);
        if inside.is_none_or(|end| end > self.end) {
            return Err(damaged("a section is out of the file"));
        }
        let mut bytes = vec![0; section.len as usize];
        {
            let mut file = self.file.lock().expect("class file");
            file.seek(SeekFrom::Start(section.offset))?;
            file.read_exact(&mut bytes)?;
        }
        if checksum(&bytes) != section.sum {
            let path = self.path.display();
            return Err(Error::InvalidFormat(format!(
                "{path}: class file is damaged: a checksum differs"
            )));
        }
        Ok(bytes)
    }

    /// Write a section after all others.
    fn add(&mut self, bytes: &[u8]) -> Result<Section> {
        let section = Section {
            offset: self.end,
            len: bytes.len() as u64,
            sum: checksum(bytes),
        };
        let end = self.end;
        let file = self.file();
        file.seek(SeekFrom::Start(end))?;
        file.write_all(bytes)?;
        self.end += section.len;
        Ok(section)
    }

    /// Add lists with the next numbers.
    pub(super) fn add_lists<L: AsRef<[u32]> + Sync>(&mut self, lists: &[L]) -> Result<()> {
        if lists.is_empty() {
            return Ok(());
        }
        let blocks: Vec<Vec<u8>> = lists
            .par_chunks(BLOCK)
            .map(|lists| {
                let mut out = Vec::new();
                lists::write(&mut out, lists);
                out
            })
            .collect();
        let blocks = blocks.iter().map(|b| self.add(b)).collect::<Result<_>>()?;
        let (first, count) = (self.directory.classes, lists.len() as u32);
        self.directory.classes = first
            .checked_add(count)
            .ok_or_else(|| Error::InvalidFormat("too many classes for one file".into()))?;
        self.directory.segments.push(Segment {
            first,
            count,
            blocks,
        });
        Ok(())
    }

    pub(super) fn classes(&self) -> u32 {
        self.directory.classes
    }

    pub(super) fn add_sample(&mut self, name: String, bytes: &[u8]) -> Result<()> {
        let section = self.add(bytes)?;
        self.places
            .insert(name.clone(), self.directory.samples.len());
        self.directory.samples.push((name, section));
        Ok(())
    }

    /// Write the directory. What was added counts from now on.
    pub(super) fn finish(&mut self) -> Result<()> {
        let directory = self.directory.write();
        let section = self.add(&directory)?;
        // The sections have to be there before anything refers to them.
        self.file().sync_data()?;
        self.add(&directory::trailer(&section))?;
        let end = self.end;
        self.file().set_len(end)?;
        self.file().sync_data()?;
        // On Windows, nobody else can read a locked file.
        let _ = self.file().unlock();
        Ok(())
    }
}

/// A block of a segment.
struct Block {
    first: u32,
    count: u32,
    section: Section,
}

fn lock(path: &Path, file: &File) -> Result<()> {
    match file.try_lock() {
        Err(std::fs::TryLockError::WouldBlock) => Err(Error::InvalidFormat(format!(
            "{} is being written by another process",
            path.display()
        ))),
        // Some shared file systems have no locks.
        _ => Ok(()),
    }
}
