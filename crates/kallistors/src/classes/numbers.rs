//! Compact sequences of numbers, most of them small.
//!
//! A number below 16 is a symbol; a larger one is a symbol for its two leading
//! bits and its other bits as they are. Symbols are entropy coded with four
//! interleaved range coders (rANS), so that several are decoded at a time.
//! Frequencies are counted anew for every 65,536 numbers.

use super::bytes::{Bytes, damaged, put};
use crate::Result;

const PART: usize = 1 << 16;
const SYMBOLS: usize = 72;
/// Frequencies add up to 2 to the power of this.
const SCALE: u32 = 12;
/// States of the coders are at least this, and below 65,536 times as much.
const LOW: u32 = 1 << 15;

/// Symbol of a number, how many bits it leaves out, and these.
#[inline]
fn split(value: u32) -> (usize, u32, u32) {
    if value < 16 {
        return (value as usize, 0, 0);
    }
    let left = 30 - value.leading_zeros();
    let symbol = 16 + (left - 3) * 2 + ((value >> left) & 1);
    (symbol as usize, left, value & ((1 << left) - 1))
}

/// The number of a symbol whose other bits are zero, and how many these are.
const fn base(symbol: u32) -> (u32, u32) {
    if symbol < 16 {
        return (symbol, 0);
    }
    let left = (symbol - 16) / 2 + 3;
    ((2 + (symbol & 1)) << left, left)
}

/// Append a sequence.
pub(super) fn write(out: &mut Vec<u8>, values: &[u32]) {
    put(out, values.len() as u64);
    values.chunks(PART).for_each(|part| write_part(out, part));
}

fn write_part(out: &mut Vec<u8>, values: &[u32]) {
    let mut counts = [0; SYMBOLS];
    values.iter().for_each(|&v| counts[split(v).0] += 1);
    let frequencies = scaled(&counts, values.len());
    let mut starts = [0; SYMBOLS];
    let mut start = 0;
    let used = frequencies.iter().filter(|&&f| f > 0).count();
    out.push(used as u8);
    for (symbol, &frequency) in frequencies.iter().enumerate() {
        starts[symbol] = start;
        start += frequency;
        if frequency > 0 {
            out.push(symbol as u8);
            put(out, u64::from(frequency));
        }
    }
    // The decoder starts at the end of what the coder wrote.
    let mut states = [LOW; 4];
    let mut words: Vec<u16> = Vec::new();
    for (at, &value) in values.iter().enumerate().rev() {
        let symbol = split(value).0;
        let (state, frequency) = (&mut states[at % 4], frequencies[symbol]);
        if *state >= ((LOW >> SCALE) << 16) * frequency {
            words.push(*state as u16);
            *state >>= 16;
        }
        *state = ((*state / frequency) << SCALE) + *state % frequency + starts[symbol];
    }
    let mut bits = Vec::new();
    let (mut open, mut filled) = (0u64, 0);
    for &value in values {
        let (_, len, rest) = split(value);
        open |= u64::from(rest) << filled;
        filled += len;
        while filled >= 8 {
            bits.push(open as u8);
            open >>= 8;
            filled -= 8;
        }
    }
    if filled > 0 {
        bits.push(open as u8);
    }
    put(out, words.len() as u64);
    put(out, bits.len() as u64);
    states.iter().for_each(|s| out.extend(s.to_le_bytes()));
    words.iter().rev().for_each(|w| out.extend(w.to_le_bytes()));
    out.extend(bits);
}

/// Frequencies in proportion to `counts` that add up to `1 << SCALE`.
fn scaled(counts: &[u32; SYMBOLS], total: usize) -> [u32; SYMBOLS] {
    let mut frequencies = counts.map(|count| {
        let share = (u64::from(count) << SCALE) / total as u64;
        (share as u32).max(u32::from(count > 0))
    });
    loop {
        let sum: u32 = frequencies.iter().sum();
        let largest = frequencies.iter_mut().max().expect("symbols");
        match sum.checked_sub(1 << SCALE) {
            Some(0) => return frequencies,
            Some(over) => *largest -= over.min(*largest / 2),
            None => *largest += (1 << SCALE) - sum,
        }
    }
}

/// Read a sequence, in place of what is in `values`.
pub(super) fn read(bytes: &mut Bytes<'_>, values: &mut Vec<u32>) -> Result<()> {
    let count = bytes.count()?;
    values.clear();
    while values.len() < count {
        read_part(bytes, values, PART.min(count - values.len()))?;
    }
    Ok(())
}

/// Of a state's low bits: the symbol's frequency and the offset within it,
/// its base and how many bits follow.
#[derive(Clone, Copy, Default)]
struct Slot {
    frequency: u16,
    offset: u16,
    base: u32,
    bits: u32,
}

fn read_part(bytes: &mut Bytes<'_>, values: &mut Vec<u32>, count: usize) -> Result<()> {
    let mut slots = [Slot::default(); 1 << SCALE];
    let mut start = 0usize;
    let [used] = bytes.array()?;
    for _ in 0..used {
        let [symbol] = bytes.array()?;
        let frequency = bytes.count()?;
        let part = slots.get_mut(start..start.saturating_add(frequency));
        let part = part.filter(|_| usize::from(symbol) < SYMBOLS);
        let (base, bits) = base(symbol.into());
        for (offset, slot) in part
            .ok_or_else(|| damaged("frequencies"))?
            .iter_mut()
            .enumerate()
        {
            *slot = Slot {
                frequency: frequency as u16,
                offset: offset as u16,
                base,
                bits,
            };
        }
        start += frequency;
    }
    if start != slots.len() {
        return Err(damaged("frequencies"));
    }
    let (words, len) = (bytes.count()?, bytes.count()?);
    let mut states = [0; 4];
    for state in &mut states {
        *state = u32::from_le_bytes(bytes.array()?);
    }
    let mut words = bytes
        .take(words.saturating_mul(2))?
        .as_chunks::<2>()
        .0
        .iter();
    let bits = bytes.take(len)?;
    let mut at = 0;
    values.reserve(count);
    for i in 0..count {
        let state = &mut states[i % 4];
        let slot = slots[*state as usize & ((1 << SCALE) - 1)];
        *state = u32::from(slot.frequency) * (*state >> SCALE) + u32::from(slot.offset);
        if *state < LOW {
            let word = words.next().ok_or_else(|| damaged("numbers"))?;
            *state = *state << 16 | u32::from(u16::from_le_bytes(*word));
        }
        let mut value = slot.base;
        if slot.bits > 0 {
            value |= (window(bits, at / 8) >> (at % 8)) as u32 & ((1 << slot.bits) - 1);
            at += slot.bits as usize;
        }
        values.push(value);
    }
    let end = states == [LOW; 4] && words.next().is_none() && at.div_ceil(8) == len;
    end.then_some(()).ok_or_else(|| damaged("numbers"))
}

/// Eight bytes from `at` on, zeros after the end.
#[inline(always)]
fn window(bits: &[u8], at: usize) -> u64 {
    if let Some(whole) = bits.get(at..at + 8) {
        return u64::from_le_bytes(whole.try_into().expect("eight bytes"));
    }
    let mut last = [0; 8];
    let rest = bits.get(at..).unwrap_or_default();
    last[..rest.len()].copy_from_slice(rest);
    u64::from_le_bytes(last)
}

/// Rising numbers as the gaps between them.
pub(super) fn gaps(rising: impl Iterator<Item = u32>) -> Vec<u32> {
    let mut next = 0;
    rising
        .map(|value| {
            let gap = value - next;
            next = value + 1;
            gap
        })
        .collect()
}

/// Undo `gaps`. The numbers have to stay below `end`.
pub(super) fn fill_gaps(gaps: &mut [u32], end: u32) -> Result<()> {
    let mut next = 0u32;
    for gap in gaps {
        let value = next.checked_add(*gap).filter(|&value| value < end);
        *gap = value.ok_or_else(|| damaged("a number is out of range"))?;
        next = *gap + 1;
    }
    Ok(())
}

/// Signed numbers in the order 0, -1, 1, -2, 2.
pub(super) fn folded(value: i64) -> u32 {
    ((value << 1) ^ (value >> 63)) as u32
}

pub(super) fn unfolded(value: u32) -> i64 {
    i64::from(value >> 1) ^ -i64::from(value & 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(values: &[u32]) -> usize {
        let mut out = Vec::new();
        write(&mut out, values);
        let (mut bytes, mut read_back) = (Bytes(&out), vec![7]);
        read(&mut bytes, &mut read_back).unwrap();
        assert!(bytes.0.is_empty());
        assert_eq!(read_back, values);
        out.len()
    }

    #[test]
    fn numbers_survive_and_get_small() {
        for value in (0..32).flat_map(|b| [1u32 << b, (1 << b) - 1, (1u32 << b) | (1 << b) >> 1]) {
            let (symbol, len, rest) = split(value);
            assert!(symbol < SYMBOLS);
            assert_eq!(base(symbol as u32), (value - rest, len), "{value}");
        }
        round_trip(&[]);
        round_trip(&[u32::MAX]);
        assert!(round_trip(&[3; 100_000]) < 60);
        let mut next = crate::quant::test_numbers(5);
        let mixed: Vec<u32> = (0..200_000)
            .map(|i| match i % 7 {
                0 => next(u32::MAX),
                1 | 2 => next(300),
                _ => next(3),
            })
            .collect();
        for len in [1, 2, 3, 4, 5, 65_535, 65_536, 65_537, 200_000] {
            round_trip(&mixed[..len]);
        }
    }

    #[test]
    fn damaged_numbers_are_an_error_or_other_numbers() {
        let mut next = crate::quant::test_numbers(6);
        let values: Vec<u32> = (0..500).map(|_| next(40)).collect();
        let mut out = Vec::new();
        write(&mut out, &values);
        for len in 0..out.len() {
            assert!(read(&mut Bytes(&out[..len]), &mut Vec::new()).is_err());
        }
        for at in 0..out.len() {
            let mut bad = out.clone();
            bad[at] ^= 1 << next(8);
            let _ = read(&mut Bytes(&bad), &mut Vec::new());
        }
    }

    #[test]
    fn gaps_and_signs_are_undone() {
        let rising = [0, 1, 5, 6, 90];
        let mut values = gaps(rising.into_iter());
        assert_eq!(values, [0, 0, 3, 0, 83]);
        fill_gaps(&mut values, 91).unwrap();
        assert_eq!(values, rising);
        assert!(fill_gaps(&mut gaps(rising.into_iter()), 90).is_err());
        for value in [0, 1, -1, 77, -78, i64::from(i32::MAX), -i64::from(i32::MAX)] {
            assert_eq!(unfolded(folded(value)), value);
        }
    }
}
