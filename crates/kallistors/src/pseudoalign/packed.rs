//! Transcript lists as bit sets of neighbouring transcripts.
//!
//! Transcripts of a gene are neighbours in the reference, so the lists of an
//! index are mostly runs with gaps. A packed list has one word per group of
//! eight transcripts: the top bit, the group's number and a bit for each
//! transcript of the list. It is about a third as long and is compared, hashed
//! and intersected like a plain list, group by group.
//!
//! The top bit tells the two kinds apart, because transcript numbers do not
//! reach it. Lists of one index are of one kind.

use std::borrow::Cow;

const PACKED: u32 = 1 << 31;
const LANES: u32 = 8;
const MEMBERS: u32 = (1 << LANES) - 1;
/// Transcripts a packed list can hold.
pub(super) const TRANSCRIPTS: usize = 1 << 26;

#[inline(always)]
pub(super) fn is_packed(list: &[u32]) -> bool {
    list.first().is_some_and(|word| word & PACKED != 0)
}

/// Append an ascending list without repeats.
pub(super) fn pack(list: &[u32], out: &mut Vec<u32>) {
    for group in list.chunk_by(|a, b| a / LANES == b / LANES) {
        debug_assert!((group[0] as usize) < TRANSCRIPTS);
        let members = group.iter().fold(0, |bits, t| bits | 1 << (t % LANES));
        out.push(PACKED | (group[0] / LANES) << LANES | members);
    }
}

fn members(word: u32) -> impl Iterator<Item = u32> {
    let first = ((word & !PACKED) >> LANES) * LANES;
    let mut left = word & MEMBERS;
    std::iter::from_fn(move || {
        let lane = (left != 0).then(|| left.trailing_zeros())?;
        left &= left - 1;
        Some(first + lane)
    })
}

/// The transcripts of a list of either kind.
pub(super) fn transcripts(list: &[u32]) -> Vec<u32> {
    if !is_packed(list) {
        return list.to_vec();
    }
    let len = list.iter().map(|w| (w & MEMBERS).count_ones() as usize);
    let mut out = Vec::with_capacity(len.sum());
    out.extend(list.iter().flat_map(|&word| members(word)));
    out
}

/// The transcript of a list of either kind, if it has just one.
#[inline]
pub(super) fn single(list: &[u32]) -> Option<u32> {
    match *list {
        [word] if word & PACKED == 0 => Some(word),
        [word] if word & MEMBERS & (word & MEMBERS).wrapping_sub(1) == 0 => members(word).next(),
        _ => None,
    }
}

/// Whether a list of either kind has this transcript.
pub(super) fn contains(list: &[u32], transcript: u32) -> bool {
    if !is_packed(list) {
        return list.binary_search(&transcript).is_ok();
    }
    let group = (PACKED >> LANES) | (transcript / LANES);
    list.binary_search_by_key(&group, |word| word >> LANES)
        .is_ok_and(|at| list[at] >> (transcript % LANES) & 1 == 1)
}

/// Words passed at once where nothing can match.
const SKIP: usize = 8;

/// Write the intersection of two packed lists to `out`; returns its length.
///
/// # Safety
/// The lists must be valid for their lengths, and `out` for as many words as
/// the shorter has. `out` may be the start of `a`.
unsafe fn intersect(a: (*const u32, usize), b: (*const u32, usize), out: *mut u32) -> usize {
    let ((a, a_len), (b, b_len)) = (a, b);
    let (mut i, mut j, mut written) = (0, 0, 0);
    // SAFETY: `i` and `j` are checked against the lengths. Only a common group
    // moves `written`, and it moves `i` and `j` too, so `written` stays below
    // the shorter length and never passes `i`.
    unsafe {
        while i < a_len && j < b_len {
            let (mut x, mut y) = (*a.add(i), *b.add(j));
            while j + SKIP < b_len && *b.add(j + SKIP) >> LANES <= x >> LANES {
                j += SKIP;
                y = *b.add(j);
            }
            while i + SKIP < a_len && *a.add(i + SKIP) >> LANES <= y >> LANES {
                i += SKIP;
                x = *a.add(i);
            }
            let common = x & y;
            let (first, second) = (x >> LANES, y >> LANES);
            let found = (first == second) & (common & MEMBERS != 0);
            // In place, a word that is still needed is replaced by itself.
            *out.add(written) = if found { common } else { x };
            written += usize::from(found);
            i += usize::from(first <= second);
            j += usize::from(second <= first);
        }
    }
    written
}

/// Fill the empty `out` with the intersection of two packed lists.
pub(super) fn intersect_into(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    debug_assert!(out.is_empty());
    out.reserve(a.len().min(b.len()));
    // SAFETY: `out` has room for the shorter list and is borrowed exclusively.
    unsafe {
        let written = intersect(
            (a.as_ptr(), a.len()),
            (b.as_ptr(), b.len()),
            out.as_mut_ptr(),
        );
        out.set_len(written);
    }
}

/// Replace the packed list `a` by its intersection with `b`.
pub(super) fn intersect_in_place(a: &mut Vec<u32>, b: &[u32]) {
    let (start, len) = (a.as_mut_ptr(), a.len());
    // SAFETY: `start` is valid for `len` words, which `b` cannot overlap.
    let written = unsafe { intersect((start, len), (b.as_ptr(), b.len()), start) };
    a.truncate(written);
}

/// Lists to intersect a read's transcripts with, once all are known.
///
/// A read from a repeat can meet dozens of unitigs with a thousand transcripts
/// each. Intersected in the order of the read, the result stays long until a
/// short list comes. The order does not change the result, so the shortest
/// lists go first.
#[derive(Default)]
pub(super) struct Later<'index>(Vec<&'index [u32]>);

impl<'index> Later<'index> {
    /// Lists that may wait before they are intersected.
    const MOST: usize = 64;

    /// Let a packed `list` wait. Returns whether it is time for `apply`.
    #[inline]
    pub(super) fn push(&mut self, list: &'index [u32]) -> bool {
        debug_assert!(is_packed(list));
        if !self.0.last().is_some_and(|last| std::ptr::eq(*last, list)) {
            self.0.push(list);
        }
        self.0.len() >= Self::MOST
    }

    #[inline]
    pub(super) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Intersect the packed list `current` with all lists that wait.
    #[inline(never)]
    pub(super) fn apply(&mut self, current: &mut Vec<u32>) {
        self.0
            .sort_unstable_by_key(|list| (list.len(), list.as_ptr()));
        self.0.dedup_by(|a, b| std::ptr::eq(*a, *b));
        for list in self.0.drain(..) {
            if current.is_empty() {
                break;
            }
            intersect_in_place(current, list);
        }
    }
}

/// The transcripts of a packed list, as `lanes` for `filter`: those whose
/// place in the list is in `keep`. It is asked for groups in ascending order.
pub(super) fn places<'a>(
    list: &'a [u32],
    keep: impl Fn(usize) -> bool + 'a,
) -> impl Fn(usize) -> u32 + 'a {
    // The next group and the place of its first transcript.
    let next = std::cell::Cell::new((0, 0));
    move |group| {
        let (mut at, mut place) = next.get();
        while at < group {
            place += (list[at] & MEMBERS).count_ones() as usize;
            at += 1;
        }
        next.set((at, place));
        let mut lanes = 0;
        let mut left = list[group] & MEMBERS;
        while left != 0 {
            if keep(place) {
                lanes |= left.isolate_lowest_one();
            }
            left &= left - 1;
            place += 1;
        }
        lanes
    }
}

/// Keep the transcripts that `lanes` selects from the block with these
/// `members`; `lanes` gets the place of a group in the block.
pub(super) fn filter<'a>(
    list: Cow<'a, [u32]>,
    block: &[u32],
    lanes: impl Fn(usize) -> u32,
) -> Cow<'a, [u32]> {
    let mut at = 0;
    let mut keep = |word: u32| {
        while block.get(at).is_some_and(|b| b >> LANES < word >> LANES) {
            at += 1;
        }
        match block.get(at) {
            Some(&b) if b >> LANES == word >> LANES => word & (b & lanes(at) | !MEMBERS),
            _ => 0,
        }
    };
    let mut filtered = match list {
        Cow::Borrowed(words) => {
            let changed = words.iter().map(|&word| (word, keep(word)));
            let Some((first, (_, word))) = changed.enumerate().find(|(_, (old, new))| old != new)
            else {
                return Cow::Borrowed(words);
            };
            let mut filtered = Vec::with_capacity(words.len());
            filtered.extend_from_slice(&words[..first]);
            filtered.push(word);
            filtered.extend(words[first + 1..].iter().map(|&word| keep(word)));
            filtered
        }
        Cow::Owned(mut words) => {
            words.iter_mut().for_each(|word| *word = keep(*word));
            words
        }
    };
    filtered.retain(|word| word & MEMBERS != 0);
    Cow::Owned(filtered)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lists_that_wait_give_the_intersection_of_all() {
        let mut state = 11u64;
        let mut next = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) % n
        };
        let (mut empty, mut kept) = (0, 0);
        for round in 0..300 {
            let lists: Vec<Vec<u32>> = (0..1 + next(90))
                .map(|_| {
                    let dense = if round % 5 == 0 { 50 } else { 90 } + next(10);
                    (0..2000).filter(|_| next(100) < dense).collect()
                })
                .collect();
            let packed: Vec<Vec<u32>> = lists
                .iter()
                .map(|list| {
                    let mut out = Vec::new();
                    pack(list, &mut out);
                    out
                })
                .collect();
            let mut expected = lists[0].clone();
            let mut current = packed[0].clone();
            let mut later = Later::default();
            for _ in 0..2 * lists.len() + round % 7 {
                let at = next(lists.len() as u64) as usize;
                expected.retain(|t| lists[at].binary_search(t).is_ok());
                if later.push(&packed[at]) {
                    later.apply(&mut current);
                    assert!(later.is_empty());
                }
            }
            later.apply(&mut current);
            assert_eq!(transcripts(&current), expected);
            empty += usize::from(expected.is_empty());
            kept += expected.len();
        }
        assert!(empty > 0 && kept > 0);
    }

    #[test]
    fn packed_lists_behave_like_plain_ones() {
        let mut state = 11u64;
        let mut next = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) % n
        };
        let mut list = || {
            let (first, range, share) = (next(300) as u32, 1 + next(600) as u32, 1 + next(20));
            let list: Vec<u32> = (first..first + range)
                .filter(|_| next(share) == 0)
                .collect();
            let mut packed = Vec::new();
            pack(&list, &mut packed);
            (list, packed)
        };
        for _ in 0..5000 {
            let ((a, packed_a), (b, packed_b)) = (list(), list());
            assert_eq!(transcripts(&packed_a), a);
            assert_eq!(transcripts(&a), a);
            let one = (a.len() == 1).then(|| a[0]);
            assert_eq!((single(&a), single(&packed_a)), (one, one));
            for t in 0..910 {
                assert_eq!(contains(&packed_a, t), a.contains(&t));
            }
            let common: Vec<u32> = a.iter().copied().filter(|t| b.contains(t)).collect();
            let mut out = Vec::new();
            intersect_into(&packed_a, &packed_b, &mut out);
            assert_eq!(transcripts(&out), common);
            let mut place = packed_a.clone();
            intersect_in_place(&mut place, &packed_b);
            assert_eq!(place, out);

            // By the place in the list.
            let third = |i: usize| i % 3 != 1;
            let expected: Vec<u32> = a
                .iter()
                .copied()
                .filter(|t| b.binary_search(t).is_ok_and(third))
                .collect();
            let kept = filter(
                Cow::Borrowed(&packed_a),
                &packed_b,
                places(&packed_b, third),
            );
            assert_eq!(transcripts(&kept), expected);

            let odd = |at: usize| 0x5a >> (at % 2);
            let selected = |t: &u32| {
                let at = packed_b.iter().position(|w| w >> 8 & 0x7f_ffff == t / 8);
                b.contains(t) && at.is_some_and(|at| odd(at) >> (t % 8) & 1 == 1)
            };
            let expected: Vec<u32> = a.iter().copied().filter(selected).collect();
            for list in [Cow::Borrowed(&packed_a[..]), Cow::Owned(packed_a.clone())] {
                assert_eq!(transcripts(&filter(list, &packed_b, odd)), expected);
            }
        }
    }
}
