//! Roaring bitmaps of node payloads and transcripts, in the formats of CRoaring.
//!
//! The portable format is that of the public Roaring specification
//! (<https://github.com/RoaringBitmap/RoaringFormatSpec>). The native one is a
//! tag, then an array of values or a portable bitmap, whichever is smaller.
//!
//! The native array path keeps exact reservation and set normalisation. The
//! compatibility path tries portable decoding first, then native decoding.
//! These format policies intentionally remain distinct.

/// Tags of the native format.
const ARRAY: u8 = 1;
const CONTAINERS: u8 = 2;

/// First words of a portable bitmap without and with containers of runs.
const PLAIN_COOKIE: u32 = 12_346;
const RUN_COOKIE: u32 = 12_347;
/// Bitmaps with runs and fewer containers store no offsets.
const OFFSETS_FROM: usize = 4;
/// Containers with more values are bit sets, unless they are runs.
const ARRAY_VALUES: usize = 4096;
const BITS_BYTES: usize = 8192;

/// When a container is stored as runs.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Runs {
    Never,
    /// Where they are smaller, as CRoaring does for added values.
    Smaller,
    /// Also where they are as small, as CRoaring does for an added range.
    NotLarger,
}

/// The values that share their high 16 bits, as they will be stored.
struct Container<'a> {
    values: &'a [u32],
    runs: Option<usize>,
}

impl<'a> Container<'a> {
    fn new(values: &'a [u32], policy: Runs) -> Self {
        let plain = Self { values, runs: None };
        if policy == Runs::Never {
            return plain;
        }
        let gaps = values.array_windows().filter(|[a, b]| b - a > 1).count();
        let runs = Self {
            values,
            runs: Some(gaps + 1),
        };
        if runs.size() < plain.size() + usize::from(policy == Runs::NotLarger) {
            runs
        } else {
            plain
        }
    }

    fn size(&self) -> usize {
        match self.runs {
            Some(runs) => 2 + 4 * runs,
            None if self.values.len() <= ARRAY_VALUES => 2 * self.values.len(),
            None => BITS_BYTES,
        }
    }

    fn write(&self, out: &mut Vec<u8>) {
        if let Some(runs) = self.runs {
            out.extend((runs as u16).to_le_bytes());
            for run in self.values.chunk_by(|a, b| b - a == 1) {
                out.extend((run[0] as u16).to_le_bytes());
                out.extend((run.len() as u16).wrapping_sub(1).to_le_bytes());
            }
        } else if self.values.len() <= ARRAY_VALUES {
            out.extend(self.values.iter().flat_map(|&v| (v as u16).to_le_bytes()));
        } else {
            let start = out.len();
            out.resize(start + BITS_BYTES, 0);
            let bits = &mut out[start..];
            for value in self.values {
                let low = usize::from(*value as u16);
                bits[low / 8] |= 1 << (low % 8);
            }
        }
    }
}

/// Store the values, which may repeat and have any order.
pub(super) fn encode(values: &[u32], runs: Runs, portable: bool) -> Vec<u8> {
    let sorted;
    let values = if values.array_windows().all(|[a, b]| a < b) {
        values
    } else {
        let mut unique = values.to_vec();
        unique.sort_unstable();
        unique.dedup();
        sorted = unique;
        &sorted
    };
    let containers: Vec<_> = values
        .chunk_by(|a, b| a >> 16 == b >> 16)
        .map(|values| Container::new(values, runs))
        .collect();
    let count = containers.len();
    let any_runs = containers.iter().any(|container| container.runs.is_some());
    let offsets = !any_runs || count >= OFFSETS_FROM;
    let header = if any_runs { 4 + count.div_ceil(8) } else { 8 }
        + 4 * count
        + usize::from(offsets) * 4 * count;
    let size = header + containers.iter().map(Container::size).sum::<usize>();

    let array = 4 + 4 * values.len();
    if !portable && size >= array {
        let mut out = Vec::with_capacity(1 + array);
        out.push(ARRAY);
        out.extend((values.len() as u32).to_le_bytes());
        out.extend(values.iter().flat_map(|value| value.to_le_bytes()));
        return out;
    }
    let mut out = Vec::with_capacity(1 + size);
    if !portable {
        out.push(CONTAINERS);
    }
    if any_runs {
        out.extend((RUN_COOKIE | (count as u32 - 1) << 16).to_le_bytes());
        out.extend(containers.chunks(8).map(|eight| {
            let flags = eight.iter().enumerate();
            flags.fold(0u8, |byte, (bit, container)| {
                byte | u8::from(container.runs.is_some()) << bit
            })
        }));
    } else {
        out.extend(PLAIN_COOKIE.to_le_bytes());
        out.extend((count as u32).to_le_bytes());
    }
    for Container { values, .. } in &containers {
        out.extend(((values[0] >> 16) as u16).to_le_bytes());
        out.extend(((values.len() - 1) as u16).to_le_bytes());
    }
    if offsets {
        let mut at = header;
        for container in &containers {
            out.extend((at as u32).to_le_bytes());
            at += container.size();
        }
    }
    for container in &containers {
        container.write(&mut out);
    }
    out
}

/// Append the values of a portable bitmap. Bytes after it are ignored.
fn append_portable_to_vec(buf: &[u8], out: &mut Vec<u32>) -> Option<()> {
    let half = |bytes: &[u8; 2]| u16::from_le_bytes(*bytes);
    let (cookie, rest) = buf.split_first_chunk()?;
    let cookie = u32::from_le_bytes(*cookie);
    let (count, runs, rest) = if cookie == PLAIN_COOKIE {
        let (count, rest) = rest.split_first_chunk()?;
        (u32::from_le_bytes(*count) as usize, &[][..], rest)
    } else if cookie & 0xffff == RUN_COOKIE {
        let count = (cookie >> 16) as usize + 1;
        let (runs, rest) = rest.split_at_checked(count.div_ceil(8))?;
        (count, runs, rest)
    } else {
        return None;
    };
    if count > 1 << 16 {
        return None;
    }
    let (containers, mut rest) = rest.split_at_checked(4 * count)?;
    if runs.is_empty() || count >= OFFSETS_FROM {
        // Containers follow each other, so their offsets are not needed.
        rest = rest.get(4 * count..)?;
    }
    for (index, container) in containers.as_chunks::<4>().0.iter().enumerate() {
        let [a, b, c, d] = *container;
        let high = u32::from(half(&[a, b])) << 16;
        let len = usize::from(half(&[c, d])) + 1;
        let stored;
        if runs
            .get(index / 8)
            .is_some_and(|byte| byte >> (index % 8) & 1 == 1)
        {
            let (count, after) = rest.split_first_chunk()?;
            (stored, rest) = after.split_at_checked(4 * usize::from(half(count)))?;
            for &[a, b, c, d] in stored.as_chunks::<4>().0 {
                let first = high | u32::from(half(&[a, b]));
                let last = first + u32::from(half(&[c, d]));
                if last >> 16 != high >> 16 {
                    return None;
                }
                out.extend(first..=last);
            }
        } else if len <= ARRAY_VALUES {
            (stored, rest) = rest.split_at_checked(2 * len)?;
            let values = stored.as_chunks::<2>().0;
            out.extend(values.iter().map(|value| high | u32::from(half(value))));
        } else {
            (stored, rest) = rest.split_at_checked(BITS_BYTES)?;
            for (index, word) in stored.as_chunks::<8>().0.iter().enumerate() {
                let mut word = u64::from_le_bytes(*word);
                while word != 0 {
                    out.push(high | (index as u32 * 64 + word.trailing_zeros()));
                    word &= word - 1;
                }
            }
        }
    }
    Some(())
}

pub(super) fn deserialize_native_to_vec(buf: &[u8]) -> Option<Vec<u32>> {
    // Immutable full-node metadata becomes boxed after decoding. Reserve the
    // exact small-array length to avoid a subsequent shrink reallocation.
    // Validate its complete payload before allocating, as the decoder does.
    let capacity = if buf.first() == Some(&ARRAY) {
        let count = u32::from_le_bytes(buf.get(1..5)?.try_into().ok()?) as usize;
        let end = count.checked_mul(4)?.checked_add(5)?;
        buf.get(5..end)?;
        count
    } else {
        0
    };
    let mut out = Vec::with_capacity(capacity);
    append_native_to_vec(buf, &mut out)?;
    Some(out)
}

pub(crate) fn append_native_to_vec(buf: &[u8], out: &mut Vec<u32>) -> Option<()> {
    if buf.first() == Some(&ARRAY) {
        let count = u32::from_le_bytes(buf.get(1..5)?.try_into().ok()?) as usize;
        let end = count.checked_mul(4)?.checked_add(5)?;
        let payload = buf.get(5..end)?;
        let start = out.len();
        out.extend(
            payload
                .as_chunks::<4>()
                .0
                .iter()
                .map(|word| u32::from_le_bytes(*word)),
        );
        if out[start..].windows(2).any(|pair| pair[0] >= pair[1]) {
            out[start..].sort_unstable();
            let mut write = start;
            for read in start..out.len() {
                let value = out[read];
                if write == start || out[write - 1] != value {
                    out[write] = value;
                    write += 1;
                }
            }
            out.truncate(write);
        }
        return Some(());
    }
    let (&CONTAINERS, portable) = buf.split_first()? else {
        return None;
    };
    append_portable_to_vec(portable, out)
}

pub(crate) fn deserialize_compatible_to_vec(buf: &[u8]) -> Option<Vec<u32>> {
    let mut out = Vec::new();
    if append_portable_to_vec(buf, &mut out).is_none() {
        out.clear();
        append_native_to_vec(buf, &mut out)?;
    }
    Some(out)
}
