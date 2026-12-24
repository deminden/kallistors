//! Parallel decoding of gzip files that consist of many small members.
//!
//! Block-compressed FASTQ writers (fasterp's `FP` subfield, BGZF's `BC`) emit
//! many small gzip members and store each member's compressed length in its
//! header. A splitter thread cuts the file into whole members without inflating
//! them, a few workers inflate members concurrently, and the reader hands the
//! output back in file order. Every stage is connected by a bounded channel,
//! so a slow consumer stops the splitter instead of growing memory.
//!
//! The output is byte-identical to sequential multi-member decoding: each
//! member is inflated and CRC-checked from its exact start, and members are
//! concatenated in order. A member whose stated size disagrees with what the
//! decoder consumes is an error. If a later member has no size field, the
//! splitter decodes the rest of the file sequentially itself.
//!
//! Other writers, fastp among them, also emit many small members, but without
//! sizes. Their members all start with the same ten header bytes, which are
//! cut points: ten given bytes practically never occur inside compressed data.
//! If a cut turns out to be wrong all the same, the piece fails to inflate or
//! to match its CRC, and the reader starts over sequentially, skipping what it
//! has handed out.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::PathBuf;
use std::thread::JoinHandle;

use crossbeam_channel::{Receiver, Sender, bounded};

/// Inflate workers per file. Two keep a paired-end run's producers ahead of
/// eight mapping workers on the measured hardware.
pub(crate) const WORKERS: usize = 2;
/// Members in flight per worker, bounding memory to a few MiB per file.
const QUEUE_PER_WORKER: usize = 4;
/// Output chunk size for the sequential fallback.
const FALLBACK_CHUNK: usize = 1 << 20;

/// Fixed gzip header bytes up to and including XLEN.
const HEADER_WITH_XLEN: usize = 12;
/// Gzip header without optional fields.
const PLAIN_HEADER: usize = 10;
/// How far to look for a second member before deciding against cutting.
const PROBE: u64 = 1 << 20;
const READ: usize = 1 << 20;
/// Members go to a worker together until they have this many bytes. Handing
/// over each small member on its own costs more in waiting than in work.
const JOB: usize = 256 << 10;

/// Complete gzip members, in file order.
#[derive(Default)]
struct Job {
    sequence: u64,
    members: Vec<u8>,
    /// Size of the content by the members' trailers.
    size: usize,
}

/// The content size in the trailer of a member, modulo 2^32.
fn trailer_size(member: &[u8]) -> usize {
    member
        .last_chunk()
        .map_or(0, |size| u32::from_le_bytes(*size) as usize)
}

type Output = (u64, std::io::Result<Vec<u8>>);

/// Compressed length of a gzip member, read from its FEXTRA subfields:
/// fasterp's `FP` (four-byte total member size) or BGZF's `BC` (BSIZE, the
/// total size minus one). `None` when the header carries neither.
pub(crate) fn member_size(header: &[u8], extra: &[u8]) -> Option<usize> {
    if header.len() < HEADER_WITH_XLEN
        || header[0] != 0x1f
        || header[1] != 0x8b
        || header[2] != 8
        || header[3] & 4 == 0
    {
        return None;
    }
    let mut fields = extra;
    while fields.len() >= 4 {
        let len = u16::from_le_bytes([fields[2], fields[3]]) as usize;
        let data = fields.get(4..4 + len)?;
        match (&fields[..2], len) {
            (b"FP", 4) => {
                return Some(u32::from_le_bytes(data.try_into().ok()?) as usize);
            }
            (b"BC", 2) => return Some(u16::from_le_bytes([data[0], data[1]]) as usize + 1),
            _ => fields = &fields[4 + len..],
        }
    }
    None
}

/// Whether the first member of `file` records its size, without consuming it.
pub(crate) fn has_sized_members(file: &mut BufReader<File>) -> std::io::Result<bool> {
    let buffer = file.fill_buf()?;
    let Some(header) = buffer.get(..HEADER_WITH_XLEN) else {
        return Ok(false);
    };
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    let Some(extra) = buffer.get(HEADER_WITH_XLEN..HEADER_WITH_XLEN + xlen) else {
        return Ok(false);
    };
    Ok(member_size(header, extra).is_some_and(|size| size >= HEADER_WITH_XLEN + xlen + 8))
}

/// The header of the first member if it has no optional fields and another
/// member with the same header starts soon after it.
pub(crate) fn repeated_header(mut file: File) -> std::io::Result<Option<[u8; PLAIN_HEADER]>> {
    let mut start = Vec::new();
    Read::by_ref(&mut file)
        .take(PROBE)
        .read_to_end(&mut start)?;
    let Some((header, rest)) = start.split_first_chunk::<PLAIN_HEADER>() else {
        return Ok(None);
    };
    Ok(
        (header.starts_with(&[0x1f, 0x8b, 8, 0]) && memchr::memmem::find(rest, header).is_some())
            .then_some(*header),
    )
}

pub struct ParallelGzReader {
    outputs: Receiver<Output>,
    pending: BTreeMap<u64, std::io::Result<Vec<u8>>>,
    next: u64,
    current: Vec<u8>,
    position: usize,
    threads: Vec<JoinHandle<()>>,
    /// Set if the cuts are guesses: the file to start over with.
    cut_file: Option<PathBuf>,
    handed_out: u64,
    sequential: Option<Box<flate2::bufread::MultiGzDecoder<BufReader<File>>>>,
}

impl ParallelGzReader {
    pub(crate) fn new(file: BufReader<File>, workers: usize) -> Self {
        Self::with_splitter(None, workers, move |jobs, outputs| {
            split_members(file, jobs, outputs)
        })
    }

    /// Read a file whose members all start with `header`.
    pub(crate) fn with_repeated_header(
        path: PathBuf,
        file: File,
        header: [u8; PLAIN_HEADER],
        workers: usize,
    ) -> Self {
        Self::with_splitter(Some(path), workers, move |jobs, outputs| {
            split_at_headers(file, &header, jobs, outputs)
        })
    }

    /// Decode a file in order on a thread of its own, so that the reader's
    /// thread only has to look for records.
    pub(crate) fn in_order(file: BufReader<File>) -> Self {
        Self::with_splitter(None, 0, move |_, outputs| {
            decode_sequentially(flate2::bufread::MultiGzDecoder::new(file), 0, outputs);
        })
    }

    fn with_splitter(
        cut_file: Option<PathBuf>,
        workers: usize,
        split: impl FnOnce(&Sender<Job>, &Sender<Output>) + Send + 'static,
    ) -> Self {
        let queue = workers.max(WORKERS) * QUEUE_PER_WORKER;
        let (jobs_tx, jobs_rx) = bounded::<Job>(queue);
        let (outputs_tx, outputs_rx) = bounded::<Output>(queue);
        let mut threads = Vec::with_capacity(workers + 1);
        for _ in 0..workers {
            let jobs = jobs_rx.clone();
            let outputs = outputs_tx.clone();
            threads.push(std::thread::spawn(move || inflate_members(&jobs, &outputs)));
        }
        threads.push(std::thread::spawn(move || split(&jobs_tx, &outputs_tx)));
        Self {
            outputs: outputs_rx,
            pending: BTreeMap::new(),
            next: 0,
            current: Vec::new(),
            position: 0,
            threads,
            cut_file,
            handed_out: 0,
            sequential: None,
        }
    }

    /// Make the next member's output current. `false` at end of input.
    fn advance(&mut self) -> std::io::Result<bool> {
        if let Some(decoder) = &mut self.sequential {
            self.position = 0;
            self.current.clear();
            decoder
                .by_ref()
                .take(FALLBACK_CHUNK as u64)
                .read_to_end(&mut self.current)?;
            return Ok(!self.current.is_empty());
        }
        loop {
            match self.pending.remove(&self.next) {
                Some(Ok(output)) => {
                    self.next += 1;
                    self.handed_out += output.len() as u64;
                    self.current = output;
                    self.position = 0;
                    return Ok(true);
                }
                Some(Err(error)) => {
                    let Some(path) = self.cut_file.take() else {
                        return Err(error);
                    };
                    self.stop();
                    let file = BufReader::with_capacity(READ, File::open(path)?);
                    let mut decoder = flate2::bufread::MultiGzDecoder::new(file);
                    let skipped = std::io::copy(
                        &mut decoder.by_ref().take(self.handed_out),
                        &mut std::io::sink(),
                    )?;
                    if skipped != self.handed_out {
                        return Err(error);
                    }
                    self.sequential = Some(Box::new(decoder));
                    return self.advance();
                }
                None => {}
            }
            match self.outputs.recv() {
                Ok((sequence, output)) => {
                    self.pending.insert(sequence, output);
                }
                // Every sender is gone and nothing is pending: end of input.
                Err(_) => return Ok(false),
            }
        }
    }

    fn stop(&mut self) {
        // Closing the output channel makes the splitter and workers stop.
        let (_, closed) = bounded(0);
        self.outputs = closed;
        for thread in self.threads.drain(..) {
            let _ = thread.join();
        }
    }
}

impl Drop for ParallelGzReader {
    fn drop(&mut self) {
        self.stop();
    }
}

impl Read for ParallelGzReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let available = self.fill_buf()?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        self.consume(count);
        Ok(count)
    }
}

impl BufRead for ParallelGzReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.position == self.current.len() {
            if !self.advance()? {
                return Ok(&[]);
            }
        }
        Ok(&self.current[self.position..])
    }

    fn consume(&mut self, amount: usize) {
        self.position = (self.position + amount).min(self.current.len());
    }
}

fn invalid(message: &str) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, message.to_string())
}

/// Cut the file into members by their recorded sizes. A member without a
/// size switches the rest of the file to sequential decoding here.
fn split_members(mut file: BufReader<File>, jobs: &Sender<Job>, outputs: &Sender<Output>) {
    let mut sequence = 0u64;
    let mut pending = Job::default();
    loop {
        let mut header = [0u8; HEADER_WITH_XLEN];
        match read_full(&mut file, &mut header) {
            Ok(0) => {
                if !pending.members.is_empty() {
                    let _ = jobs.send(pending);
                }
                return;
            }
            Ok(HEADER_WITH_XLEN) => {}
            Ok(_) => {
                let _ = outputs.send((sequence, Err(invalid("truncated gzip member header"))));
                return;
            }
            Err(error) => {
                let _ = outputs.send((sequence, Err(error)));
                return;
            }
        }
        let xlen = if header[3] & 4 != 0 {
            u16::from_le_bytes([header[10], header[11]]) as usize
        } else {
            0
        };
        let mut extra = vec![0u8; xlen];
        if header[3] & 4 != 0
            && let Err(error) = file.read_exact(&mut extra)
        {
            let _ = outputs.send((sequence, Err(error)));
            return;
        }
        let Some(size) =
            member_size(&header, &extra).filter(|&size| size >= HEADER_WITH_XLEN + xlen + 8)
        else {
            // No usable size: decode this member and the rest in order here.
            if !pending.members.is_empty() {
                if jobs.send(pending).is_err() {
                    return;
                }
                sequence += 1;
            }
            let mut prefix = header.to_vec();
            if header[3] & 4 != 0 {
                prefix.extend_from_slice(&extra);
            } else {
                // Without FEXTRA the last two header bytes start the next field.
                prefix.truncate(10);
                prefix.extend_from_slice(&header[10..]);
            }
            let rest = std::io::Cursor::new(prefix).chain(file);
            let decoder = flate2::read::MultiGzDecoder::new(rest);
            decode_sequentially(decoder, sequence, outputs);
            return;
        };
        let start = pending.members.len();
        pending.members.reserve(size.max(JOB));
        pending.members.extend_from_slice(&header);
        pending.members.extend_from_slice(&extra);
        pending.members.resize(start + size, 0);
        let rest = &mut pending.members[start + HEADER_WITH_XLEN + xlen..];
        if let Err(error) = file.read_exact(rest) {
            let _ = outputs.send((sequence, Err(error)));
            return;
        }
        pending.size += trailer_size(&pending.members);
        if pending.members.len() >= JOB {
            sequence += 1;
            let next = Job {
                sequence,
                ..Job::default()
            };
            if jobs.send(std::mem::replace(&mut pending, next)).is_err() {
                return;
            }
        }
    }
}

/// Cut the file before every occurrence of `header`.
fn split_at_headers(
    mut file: File,
    header: &[u8; PLAIN_HEADER],
    jobs: &Sender<Job>,
    outputs: &Sender<Output>,
) {
    let finder = memchr::memmem::Finder::new(header);
    let mut data: Vec<u8> = Vec::new();
    let mut sequence = 0;
    let mut size = 0;
    let mut end = false;
    while !end {
        let known = data.len();
        match Read::by_ref(&mut file)
            .take(READ as u64)
            .read_to_end(&mut data)
        {
            Ok(count) => end = count == 0,
            Err(error) => {
                let _ = outputs.send((sequence, Err(error)));
                return;
            }
        }
        // A header can straddle the old end. The first piece starts with one.
        let mut start = 0;
        let mut from = known.saturating_sub(PLAIN_HEADER - 1).max(1);
        while let Some(found) = data.get(from..).and_then(|rest| finder.find(rest)) {
            let cut = from + found;
            size += trailer_size(&data[..cut]);
            if cut - start >= JOB {
                let members = data[start..cut].to_vec();
                let job = Job {
                    sequence,
                    members,
                    size: std::mem::take(&mut size),
                };
                if jobs.send(job).is_err() {
                    return;
                }
                sequence += 1;
                start = cut;
            }
            from = cut + 1;
        }
        data.drain(..start);
    }
    if !data.is_empty() {
        size += trailer_size(&data);
        let _ = jobs.send(Job {
            sequence,
            members: data,
            size,
        });
    }
}

fn decode_sequentially(mut decoder: impl Read, mut sequence: u64, outputs: &Sender<Output>) {
    loop {
        let mut chunk = vec![0u8; FALLBACK_CHUNK];
        let mut filled = 0;
        while filled < chunk.len() {
            match decoder.read(&mut chunk[filled..]) {
                Ok(0) => break,
                Ok(count) => filled += count,
                Err(error) => {
                    let _ = outputs.send((sequence, Err(error)));
                    return;
                }
            }
        }
        if filled == 0 {
            return;
        }
        chunk.truncate(filled);
        if outputs.send((sequence, Ok(chunk))).is_err() {
            return;
        }
        sequence += 1;
    }
}

fn inflate_members(jobs: &Receiver<Job>, outputs: &Sender<Output>) {
    while let Ok(job) = jobs.recv() {
        if outputs.send((job.sequence, inflate(&job))).is_err() {
            return;
        }
    }
}

/// Inflate the members of a job. They must span its bytes without a break.
fn inflate(job: &Job) -> std::io::Result<Vec<u8>> {
    let mut input = job.members.as_slice();
    // Deflate cannot shrink data further than this.
    let mut output = Vec::with_capacity(job.size.min(input.len().saturating_mul(1032)));
    while !input.is_empty() {
        flate2::bufread::GzDecoder::new(&mut input).read_to_end(&mut output)?;
    }
    Ok(output)
}

fn read_full(file: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match file.read(&mut buf[filled..])? {
            0 => break,
            count => filled += count,
        }
    }
    Ok(filled)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn member(payload: &[u8], tag: &[u8; 2]) -> Vec<u8> {
        let mut body = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::fast());
        body.write_all(payload).unwrap();
        let body = body.finish().unwrap();
        let data_len = if tag == b"FP" { 4 } else { 2 };
        let total = HEADER_WITH_XLEN + 4 + data_len + body.len() + 8;
        let mut out = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff];
        out.extend_from_slice(&((4 + data_len) as u16).to_le_bytes());
        out.extend_from_slice(tag);
        out.extend_from_slice(&(data_len as u16).to_le_bytes());
        if tag == b"FP" {
            out.extend_from_slice(&(total as u32).to_le_bytes());
        } else {
            out.extend_from_slice(&((total - 1) as u16).to_le_bytes());
        }
        out.extend_from_slice(&body);
        let mut crc = flate2::Crc::new();
        crc.update(payload);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
        assert_eq!(out.len(), total);
        out
    }

    fn decode(bytes: &[u8]) -> std::io::Result<Vec<u8>> {
        let path = std::env::temp_dir().join(format!(
            "kallistors-pgz-{}-{}.gz",
            std::process::id(),
            bytes.len()
        ));
        std::fs::write(&path, bytes).unwrap();
        let mut file = BufReader::new(File::open(&path).unwrap());
        assert!(has_sized_members(&mut file).unwrap());
        let mut out = Vec::new();
        let result = ParallelGzReader::new(file, WORKERS)
            .read_to_end(&mut out)
            .map(|_| out);
        std::fs::remove_file(&path).unwrap();
        result
    }

    #[test]
    fn sized_members_decode_in_order_with_sequential_tail() {
        let payloads: Vec<Vec<u8>> = (0..40u8)
            .map(|i| {
                (0..(i as usize * 997 + 1))
                    .map(|j| b"ACGT\n"[(j + i as usize) % 5])
                    .collect()
            })
            .collect();
        let mut file = Vec::new();
        let mut expected = Vec::new();
        for (i, payload) in payloads.iter().enumerate() {
            file.extend(member(payload, if i % 2 == 0 { b"FP" } else { b"BC" }));
            expected.extend_from_slice(payload);
        }
        // An ordinary member with no size field: the rest decodes in order.
        let mut plain = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        plain.write_all(b"@tail\nACGT\n+\nIIII\n").unwrap();
        file.extend(plain.finish().unwrap());
        expected.extend_from_slice(b"@tail\nACGT\n+\nIIII\n");
        file.extend(member(b"after", b"FP"));
        expected.extend_from_slice(b"after");
        assert_eq!(decode(&file).unwrap(), expected);
    }

    #[test]
    fn wrong_recorded_size_is_an_error() {
        let mut file = member(b"hello world", b"FP");
        let mut second = member(b"next", b"FP");
        // Claim four extra bytes, which belong to the following member.
        let claimed = file.len() as u32 + 4;
        file[16..20].copy_from_slice(&claimed.to_le_bytes());
        file.append(&mut second);
        assert!(decode(&file).is_err());
    }

    fn decode_cut(bytes: &[u8], name: &str) -> std::io::Result<Vec<u8>> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(name);
        std::fs::write(&path, bytes).unwrap();
        let header = repeated_header(File::open(&path).unwrap())
            .unwrap()
            .expect("several members");
        let file = File::open(&path).unwrap();
        let mut out = Vec::new();
        ParallelGzReader::with_repeated_header(path, file, header, 3)
            .read_to_end(&mut out)
            .map(|_| out)
    }

    fn plain(payload: &[u8], level: flate2::Compression) -> Vec<u8> {
        let mut encoder = flate2::write::GzEncoder::new(Vec::new(), level);
        encoder.write_all(payload).unwrap();
        encoder.finish().unwrap()
    }

    #[test]
    fn members_without_sizes_are_cut_at_their_common_header() {
        let mut state = 7u32;
        let mut text = |len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                    b"ACGTN\nFI"[(state >> 24) as usize % 8]
                })
                .collect()
        };
        let (mut file, mut expected) = (Vec::new(), Vec::new());
        for i in 0..60 {
            let payload = text(i * 1777 % 90_000);
            file.extend(plain(&payload, flate2::Compression::fast()));
            expected.extend(payload);
        }
        assert_eq!(decode_cut(&file, "a.gz").unwrap(), expected);

        // A member with another header stays attached to the one before it.
        let mut other = plain(b"other", flate2::Compression::fast());
        other[4] = 9;
        file.extend(&other);
        expected.extend(b"other");
        file.extend(plain(b"last", flate2::Compression::fast()));
        expected.extend(b"last");
        assert_eq!(decode_cut(&file, "b.gz").unwrap(), expected);

        // The header inside stored data is a wrong cut: start over in order.
        let mut trap = file[..PLAIN_HEADER].to_vec();
        trap.extend(b"rest of the stored block");
        file.extend(plain(&trap, flate2::Compression::none()));
        expected.extend(&trap);
        file.extend(plain(b"end", flate2::Compression::fast()));
        expected.extend(b"end");
        assert_eq!(decode_cut(&file, "c.gz").unwrap(), expected);

        // Damage is reported after a second look.
        let middle = file.len() / 2;
        file[middle] ^= 0x55;
        assert!(decode_cut(&file, "d.gz").is_err());
        // One member is not worth cutting.
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("one.gz");
        std::fs::write(&path, plain(b"one", flate2::Compression::fast())).unwrap();
        assert!(
            repeated_header(File::open(&path).unwrap())
                .unwrap()
                .is_none()
        );
    }
}
