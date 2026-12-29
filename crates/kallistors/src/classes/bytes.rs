//! Checked reading and writing of the parts of a class file.

use crate::{Error, Result};

pub(super) fn damaged(what: &str) -> Error {
    Error::InvalidFormat(format!("class file is damaged: {what}"))
}

/// A checksum of 64 bits; it finds accidental changes, not forgeries.
pub(super) fn checksum(bytes: &[u8]) -> u64 {
    let mut sum = [0x243f_6a88_85a3_08d3_u64, bytes.len() as u64];
    let (words, rest) = bytes.as_chunks::<8>();
    let mut last = [0; 8];
    last[..rest.len()].copy_from_slice(rest);
    for (at, word) in words.iter().chain([&last]).enumerate() {
        let lane = &mut sum[at & 1];
        *lane = (*lane ^ u64::from_le_bytes(*word)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        *lane ^= *lane >> 32;
    }
    (sum[0] ^ sum[1].rotate_left(29)).wrapping_mul(0xff51_afd7_ed55_8ccd)
}

/// Append a number, seven bits per byte.
pub(super) fn put(out: &mut Vec<u8>, mut value: u64) {
    while value > 127 {
        out.push(value as u8 | 128);
        value >>= 7;
    }
    out.push(value as u8);
}

pub(super) fn put_text(out: &mut Vec<u8>, text: &str) {
    put(out, text.len() as u64);
    out.extend_from_slice(text.as_bytes());
}

/// What is left to read.
pub(super) struct Bytes<'a>(pub(super) &'a [u8]);

impl<'a> Bytes<'a> {
    pub(super) fn take(&mut self, len: usize) -> Result<&'a [u8]> {
        let (taken, rest) = self
            .0
            .split_at_checked(len)
            .ok_or_else(|| damaged("it ends too early"))?;
        self.0 = rest;
        Ok(taken)
    }

    pub(super) fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        self.take(N)
            .map(|bytes| bytes.try_into().expect("as long as asked for"))
    }

    pub(super) fn number(&mut self) -> Result<u64> {
        let mut value = 0;
        for shift in (0..64).step_by(7) {
            let [byte] = self.array()?;
            value |= u64::from(byte & 127) << shift;
            if byte < 128 {
                return Ok(value);
            }
        }
        Err(damaged("a number is too long"))
    }

    /// A number of things that take at least a bit each.
    pub(super) fn count(&mut self) -> Result<usize> {
        let count = self.number()?;
        usize::try_from(count).map_err(|_| damaged("a count is too large"))
    }

    pub(super) fn text(&mut self) -> Result<String> {
        let len = self.count()?;
        String::from_utf8(self.take(len)?.to_vec()).map_err(|_| damaged("a name is not text"))
    }
}
