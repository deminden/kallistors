//! Blocks of class lists.
//!
//! Lists that follow each other in lexicographic order have much in common.
//! Each is stored as what it shares with one of the eight before it, the
//! lengths of alternating runs of its members that are kept and left out, and
//! the members it has beyond. Blocks do not refer to each other.

use super::bytes::{Bytes, damaged};
use super::numbers::{self, folded, unfolded};
use crate::Result;

/// Lists in a block, except for the last of a segment.
pub(super) const BLOCK: usize = 8192;
const LOOK_BACK: usize = 8;

/// The parts of a block.
#[derive(Default)]
struct Parts {
    /// How far back the similar list is; zero without one.
    back: Vec<u32>,
    /// Number of runs, without the last, for lists with a similar one.
    run_count: Vec<u32>,
    runs: Vec<u32>,
    extra_count: Vec<u32>,
    /// First extra member, relative to that of the similar or previous list.
    first: Vec<u32>,
    /// Gaps between the extra members.
    gaps: Vec<u32>,
}

impl Parts {
    fn each(&mut self) -> [&mut Vec<u32>; 6] {
        [
            &mut self.back,
            &mut self.run_count,
            &mut self.runs,
            &mut self.extra_count,
            &mut self.first,
            &mut self.gaps,
        ]
    }
}

/// Append a block of nonempty lists of rising numbers.
pub(super) fn write<L: AsRef<[u32]>>(out: &mut Vec<u8>, lists: &[L]) {
    let mut parts = Parts::default();
    let (mut runs, mut extra, mut best) = (Vec::new(), Vec::new(), (Vec::new(), Vec::new()));
    for (i, list) in lists.iter().enumerate() {
        let list = list.as_ref();
        let (mut cost, mut back) = (2 * list.len() + 2, 0);
        for far in 1..=LOOK_BACK.min(i) {
            differ(lists[i - far].as_ref(), list, &mut runs, &mut extra);
            let this = 2 * runs.len() + 3 * extra.len() + 1;
            if this < cost {
                (cost, back) = (this, far);
                std::mem::swap(&mut best.0, &mut runs);
                std::mem::swap(&mut best.1, &mut extra);
            }
        }
        parts.back.push(back as u32);
        let extra = if back > 0 {
            parts.run_count.push(best.0.len() as u32);
            parts.runs.extend(&best.0);
            best.1.as_slice()
        } else {
            list
        };
        parts.extra_count.push(extra.len() as u32);
        if let Some(&first) = extra.first() {
            // A list without a similar one still starts near the previous.
            let near = i
                .checked_sub(back.max(1))
                .map_or(0, |i| lists[i].as_ref()[0]);
            parts.first.push(folded(i64::from(first) - i64::from(near)));
            parts.gaps.extend(extra.windows(2).map(|w| w[1] - w[0] - 1));
        }
    }
    for part in parts.each() {
        numbers::write(out, part);
    }
}

/// Describe `list` by runs of members of `similar` that are in it or not, in
/// turn, without the last run, and by its other members.
fn differ(similar: &[u32], list: &[u32], runs: &mut Vec<u32>, extra: &mut Vec<u32>) {
    runs.clear();
    extra.clear();
    let (mut at, mut kept, mut run) = (0, true, 0);
    for &member in similar {
        while at < list.len() && list[at] < member {
            extra.push(list[at]);
            at += 1;
        }
        let shared = at < list.len() && list[at] == member;
        at += usize::from(shared);
        if shared != kept {
            runs.push(run);
            (run, kept) = (0, shared);
        }
        run += 1;
    }
    extra.extend_from_slice(&list[at..]);
}

/// Lists one after another.
#[derive(Default)]
pub(super) struct Lists {
    /// Where each list starts, and the end of the last.
    ends: Vec<usize>,
    members: Vec<u32>,
}

impl Lists {
    pub(super) fn get(&self, at: usize) -> &[u32] {
        &self.members[self.ends[at]..self.ends[at + 1]]
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &[u32]> {
        self.ends.windows(2).map(|w| &self.members[w[0]..w[1]])
    }
}

/// Buffers for reading blocks.
#[derive(Default)]
pub(super) struct Reader {
    parts: Parts,
    pub(super) lists: Lists,
}

impl Reader {
    /// Read a block of `count` lists of transcripts below `transcripts`.
    pub(super) fn read(&mut self, bytes: &[u8], count: usize, transcripts: u32) -> Result<()> {
        let mut bytes = Bytes(bytes);
        for part in self.parts.each() {
            numbers::read(&mut bytes, part)?;
        }
        self.restore(count, transcripts)
            .filter(|_| bytes.0.is_empty())
            .ok_or_else(|| damaged("class lists"))
    }

    /// `None` if the parts do not fit together.
    fn restore(&mut self, count: usize, transcripts: u32) -> Option<()> {
        let Lists { ends, members } = &mut self.lists;
        let parts = &self.parts;
        ends.clear();
        members.clear();
        ends.push(0);
        if parts.back.len() != count || parts.extra_count.len() != count {
            return None;
        }
        let (mut run_counts, mut runs) = (parts.run_count.iter(), parts.runs.as_slice());
        let (mut firsts, mut gaps) = (parts.first.iter(), parts.gaps.iter());
        for (i, (&back, &extras)) in parts.back.iter().zip(&parts.extra_count).enumerate() {
            let start = members.len();
            let near = i.checked_sub(back.max(1) as usize);
            let mut extra = 0;
            if extras > 0 {
                let near = near.map_or(0, |i| i64::from(members[ends[i]]));
                extra = u32::try_from(near + unfolded(*firsts.next()?)).ok()?;
            }
            let mut left = extras;
            // The next extra member, if any.
            let mut advance = |extra: &mut u32, left: &mut u32| {
                *left -= 1;
                if *left > 0 {
                    *extra = extra.checked_add(*gaps.next()?)?.checked_add(1)?;
                }
                Some(())
            };
            if back > 0 {
                let similar = near?;
                let (mut at, end) = (ends[similar], ends[similar + 1]);
                let (own, rest) = runs.split_at_checked(*run_counts.next()? as usize)?;
                runs = rest;
                // The last run is as long as what is left.
                for run in 0..=own.len() {
                    let run_end = match own.get(run) {
                        Some(&len) => at.checked_add(len as usize).filter(|&to| to <= end)?,
                        None => end,
                    };
                    let kept = run % 2 == 0;
                    if kept && left == 0 {
                        members.extend_from_within(at..run_end);
                    } else if kept {
                        for from in at..run_end {
                            let member = members[from];
                            while left > 0 && extra < member {
                                members.push(extra);
                                advance(&mut extra, &mut left)?;
                            }
                            members.push(member);
                        }
                    }
                    at = run_end;
                }
            }
            while left > 0 {
                members.push(extra);
                advance(&mut extra, &mut left)?;
            }
            let list = &members[start..];
            let rising = list.windows(2).all(|w| w[0] < w[1]);
            if !rising || *list.last()? >= transcripts {
                return None;
            }
            ends.push(members.len());
        }
        let empty = runs.is_empty() && gaps.next().is_none();
        (empty && firsts.next().is_none() && run_counts.next().is_none()).then_some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    pub(crate) fn example(count: u32, seed: u64) -> Vec<Vec<u32>> {
        let mut next = crate::quant::test_numbers(seed);
        let mut lists: Vec<Vec<u32>> = (0..count)
            .map(|_| {
                let first = next(500) * 20;
                let mut list: Vec<u32> =
                    (0..20).filter(|_| next(3) > 0).map(|t| first + t).collect();
                list.push(first + 20 + next(3000));
                list
            })
            .collect();
        lists.sort();
        lists.dedup();
        lists
    }

    #[test]
    fn blocks_give_the_lists_back() {
        for lists in [
            vec![],
            vec![vec![0]],
            vec![vec![4], vec![4, 9]],
            example(4000, 1),
        ] {
            let mut out = Vec::new();
            write(&mut out, &lists);
            let mut reader = Reader::default();
            let end = lists.iter().flatten().max().map_or(0, |m| m + 1);
            // Buffers are used again.
            for _ in 0..2 {
                reader.read(&out, lists.len(), end).unwrap();
                assert!(reader.lists.iter().eq(lists.iter().map(Vec::as_slice)));
                assert_eq!(reader.lists.iter().count(), lists.len());
            }
            if let Some(last) = lists.last() {
                assert_eq!(reader.lists.get(lists.len() - 1), last);
                assert!(reader.read(&out, lists.len(), end - 1).is_err());
            }
            assert!(reader.read(&out, lists.len() + 1, end).is_err());
        }
    }

    #[test]
    fn lists_in_any_order_are_kept() {
        let mut lists = example(300, 2);
        lists.reverse();
        let mut out = Vec::new();
        write(&mut out, &lists);
        let mut reader = Reader::default();
        reader.read(&out, lists.len(), 20_000).unwrap();
        assert!(reader.lists.iter().eq(lists.iter().map(Vec::as_slice)));
    }

    #[test]
    fn damaged_blocks_do_no_harm() {
        let lists = example(200, 3);
        let mut out = Vec::new();
        write(&mut out, &lists);
        let mut next = crate::quant::test_numbers(4);
        let mut reader = Reader::default();
        for _ in 0..3000 {
            let mut bad = out.clone();
            let at = next(bad.len() as u32) as usize;
            bad[at] ^= 1 << next(8);
            if reader.read(&bad, lists.len(), 20_000).is_ok() {
                assert_eq!(reader.lists.iter().count(), lists.len());
            }
        }
    }
}
