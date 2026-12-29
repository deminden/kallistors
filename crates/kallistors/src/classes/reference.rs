//! The transcripts that class files refer to by number.

use std::io::{Read, Write};
use std::path::Path;

use flate2::{Compression, read::ZlibDecoder, write::ZlibEncoder};

use super::bytes::{Bytes, checksum, damaged, put};
use super::numbers;
use crate::{Error, Result};

/// Names and lengths of an index's transcripts, in its order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    pub names: Vec<String>,
    pub lengths: Vec<u32>,
    pub k: u32,
    pub index_version: u64,
}

impl Reference {
    pub fn from_index(path: &Path) -> Result<Self> {
        let index = crate::index::Index::load(path)?;
        let (names, lengths) = index
            .transcripts
            .into_iter()
            .map(|t| (t.name, t.length))
            .unzip();
        Ok(Self {
            names,
            lengths,
            k: index.k,
            index_version: index.index_version,
        })
    }

    pub(super) fn identity(&self) -> Identity {
        let mut bytes = Vec::with_capacity(self.names.len() * 24);
        for (name, length) in self.names.iter().zip(&self.lengths) {
            bytes.extend_from_slice(name.as_bytes());
            bytes.push(b'\n');
            bytes.extend(length.to_le_bytes());
        }
        Identity {
            transcripts: self.names.len() as u32,
            k: self.k,
            index_version: self.index_version,
            hash: checksum(&bytes),
        }
    }

    pub(super) fn write(&self, out: &mut Vec<u8>) -> Result<()> {
        numbers::write(out, &self.lengths);
        let mut encoder = ZlibEncoder::new(Vec::new(), Compression::new(6));
        encoder.write_all(self.names.join("\n").as_bytes())?;
        out.extend(encoder.finish()?);
        Ok(())
    }

    pub(super) fn read(bytes: &[u8], identity: &Identity) -> Result<Self> {
        let mut bytes = Bytes(bytes);
        let mut lengths = Vec::new();
        numbers::read(&mut bytes, &mut lengths)?;
        let mut names = String::new();
        ZlibDecoder::new(bytes.0).read_to_string(&mut names)?;
        let names = if lengths.is_empty() {
            Vec::new()
        } else {
            names.split('\n').map(str::to_owned).collect()
        };
        let reference = Self {
            names,
            lengths,
            k: identity.k,
            index_version: identity.index_version,
        };
        if reference.names.len() != reference.lengths.len() || reference.identity() != *identity {
            return Err(damaged("transcripts"));
        }
        Ok(reference)
    }
}

/// What tells whether two files number the same transcripts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Identity {
    pub(super) transcripts: u32,
    pub(super) k: u32,
    pub(super) index_version: u64,
    hash: u64,
}

impl Identity {
    pub(super) fn write(&self, out: &mut Vec<u8>) {
        put(out, self.transcripts.into());
        put(out, self.k.into());
        put(out, self.index_version);
        out.extend(self.hash.to_le_bytes());
    }

    pub(super) fn read(bytes: &mut Bytes<'_>) -> Result<Self> {
        let small = |value: u64| u32::try_from(value).map_err(|_| damaged("reference"));
        Ok(Self {
            transcripts: small(bytes.number()?)?,
            k: small(bytes.number()?)?,
            index_version: bytes.number()?,
            hash: u64::from_le_bytes(bytes.array()?),
        })
    }

    pub(super) fn check(&self, other: &Self, what: &str) -> Result<()> {
        if self == other {
            return Ok(());
        }
        Err(Error::InvalidFormat(format!(
            "{what} belongs to another index: it has {} transcripts and k = {}, not {} and {}, or other names or lengths",
            other.transcripts, other.k, self.transcripts, self.k
        )))
    }
}
