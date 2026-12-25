use core::range::RangeInclusive;

use crate::dna::{HASH_CODES, HASH_COMP_CODES, INVALID_BASE_CODE};
use crate::index::bifrost::{encode_minimizer_rep, wyhash};

use crate::minimizer_hash::{REP_HASH_VALS, grouped_state};

const REP_FORWARD: [u64; 4] = [
    REP_HASH_VALS[0],
    REP_HASH_VALS[1],
    REP_HASH_VALS[3],
    REP_HASH_VALS[2],
];
const REP_COMPLEMENT: [u64; 4] = [
    REP_HASH_VALS[2],
    REP_HASH_VALS[3],
    REP_HASH_VALS[1],
    REP_HASH_VALS[0],
];
const REP_REMOVE_FORWARD: [[u64; 4]; 33] = {
    let mut table = [[0; 4]; 33];
    let mut g = 0;
    while g <= 32 {
        let mut base = 0;
        while base < 4 {
            table[g][base] = REP_FORWARD[base].rotate_left(g as u32);
            base += 1;
        }
        g += 1;
    }
    table
};
const REP_ADD_REVERSE: [[u64; 4]; 33] = {
    let mut table = [[0; 4]; 33];
    let mut g = 1;
    while g <= 32 {
        let mut base = 0;
        while base < 4 {
            table[g][base] = REP_COMPLEMENT[base].rotate_left((g - 1) as u32);
            base += 1;
        }
        g += 1;
    }
    table
};
const COMP_BASES: [u8; 256] = {
    let mut bases = [0; 256];
    bases[b'A' as usize] = b'T';
    bases[b'a' as usize] = b'T';
    bases[b'C' as usize] = b'G';
    bases[b'c' as usize] = b'G';
    bases[b'G' as usize] = b'C';
    bases[b'g' as usize] = b'C';
    bases[b'T' as usize] = b'A';
    bases[b't' as usize] = b'A';
    bases
};

#[inline]
fn bifrost_neighbor_bounds(k: usize, g: usize) -> Option<RangeInclusive<usize>> {
    // Bifrost minHashKmer(..., neighbor_hash=true) scans [shift, k-g-shift] inclusive.
    // With shift=1 this is [1, k-g-1].
    let shift = 1usize;
    if k < g + shift + 1 {
        return None;
    }
    let end = k.checked_sub(g + shift)?;
    if end < shift {
        None
    } else {
        Some(RangeInclusive {
            start: shift,
            last: end,
        })
    }
}

#[inline]
fn strict_bounds(k: usize, g: usize) -> Option<RangeInclusive<usize>> {
    if k < g + 2 {
        return None;
    }
    let start = 1usize;
    let mut end = k.saturating_sub(g + 2);
    if end < start {
        end = start;
    }
    Some(RangeInclusive { start, last: end })
}

/// The words with the lowest hash among the windows, and that hash.
fn best_minimizers(
    seq: &[u8],
    g: usize,
    windows: RangeInclusive<usize>,
) -> Option<(u64, MinimizerCandidates)> {
    let mut best_hash: Option<u64> = None;
    let mut best: Vec<([u8; 8], usize)> = Vec::new();
    for pos in windows {
        let slice = &seq[pos..pos + g];
        let h = rep_hash(slice)?;
        let bytes = encode_minimizer_rep(slice)?;
        match best_hash {
            None => {
                best_hash = Some(h);
                best.push((bytes, pos));
            }
            Some(min) if h < min => {
                best_hash = Some(h);
                best.clear();
                best.push((bytes, pos));
            }
            Some(min) if h == min => {
                best.push((bytes, pos));
            }
            _ => {}
        }
    }
    best_hash.map(|hash| (hash, best))
}

pub(super) fn minimizers_for_kmer(seq: &[u8], g: usize) -> Option<Vec<([u8; 8], usize)>> {
    let bounds = strict_bounds(seq.len(), g)?;
    best_minimizers(seq, g, bounds).map(|(_, best)| best)
}

pub(super) fn minimizers_for_kmer_into(
    seq: &[u8],
    g: usize,
    out: &mut Vec<([u8; 8], usize)>,
) -> bool {
    let Some(bounds) = strict_bounds(seq.len(), g) else {
        out.clear();
        return false;
    };
    out.clear();
    let mut best_hash: Option<u64> = None;
    for pos in bounds {
        let slice = &seq[pos..pos + g];
        let Some(h) = rep_hash(slice) else {
            out.clear();
            return false;
        };
        let Some(bytes) = encode_minimizer_rep(slice) else {
            out.clear();
            return false;
        };
        match best_hash {
            None => {
                best_hash = Some(h);
                out.push((bytes, pos));
            }
            Some(min) if h < min => {
                best_hash = Some(h);
                out.clear();
                out.push((bytes, pos));
            }
            Some(min) if h == min => out.push((bytes, pos)),
            _ => {}
        }
    }
    !out.is_empty()
}

/// Reuse the exact forward/reverse words already validated by the read encoder.
pub(super) fn minimizers_for_encoded_kmer_into(
    seq: &[u8],
    g: usize,
    forward: u64,
    reverse: u64,
    out: &mut Vec<([u8; 8], usize)>,
) -> bool {
    if seq.len() > 32 {
        return minimizers_for_kmer_into(seq, g, out);
    }
    if seq.len() == 31 && g == 23 {
        return minimizers_31_23(forward, reverse, out);
    }
    out.clear();
    let Some(bounds) = strict_bounds(seq.len(), g) else {
        return false;
    };
    let mask = if g == 0 { 0 } else { u64::MAX >> (64 - 2 * g) };
    let mut best_hash = None;
    let mut rolling = RepHashWindow::from_encoded(
        (forward >> (2 * (seq.len() - g - bounds.start))) & mask,
        (reverse >> (2 * bounds.start)) & mask,
        g,
    );
    let first = bounds.start;
    for pos in bounds {
        if pos > first {
            let old = ((forward >> (2 * (seq.len() - pos))) & 3) as usize;
            let new = ((forward >> (2 * (seq.len() - pos - g))) & 3) as usize;
            rolling = rolling.advance_encoded(old, new, g);
        }
        let hash = rolling.finish();
        if best_hash.is_some_and(|best| hash > best) {
            continue;
        }
        let rep = if g == 0 {
            0
        } else {
            let f = (forward >> (2 * (seq.len() - g - pos))) & mask;
            let r = (reverse >> (2 * pos)) & mask;
            f.min(r) << (64 - 2 * g)
        };
        if best_hash != Some(hash) {
            out.clear();
            best_hash = Some(hash);
        }
        out.push((rep.to_le_bytes(), pos));
    }
    !out.is_empty()
}

// Reuse five exact overlapping g-mer hashes when successive query words
// share all 30 bases. Content equality proves reuse even across read boundaries.
#[derive(Default)]
pub(super) struct PrimaryMinimizerCursor {
    previous: Option<u64>,
    hashes: [u64; 6],
    head: usize,
    last: Option<RepHashWindow>,
    minimum: u64,
    minimum_positions: u8,
}
impl PrimaryMinimizerCursor {
    #[inline]
    pub(super) fn fill(
        &mut self,
        forward: u64,
        reverse: u64,
        out: &mut Vec<([u8; 8], usize)>,
    ) -> bool {
        // A BUS ring may have rotated physical hash slots. Standard callers
        // keep their original contiguous layout; rebuild on a policy change.
        if self.head != 0 {
            self.previous = None;
            self.head = 0;
        }
        self.minimum_positions = 0;
        self.fill_impl::<false>(forward, reverse, out)
    }

    #[inline]
    pub(super) fn fill_bus(
        &mut self,
        forward: u64,
        reverse: u64,
        out: &mut Vec<([u8; 8], usize)>,
    ) -> bool {
        self.fill_impl::<true>(forward, reverse, out)
    }

    fn fill_impl<const INCREMENTAL: bool>(
        &mut self,
        forward: u64,
        reverse: u64,
        out: &mut Vec<([u8; 8], usize)>,
    ) -> bool {
        const MASK: u64 = (1u64 << 46) - 1;
        const OVERLAP: u64 = (1u64 << 60) - 1;
        let adjacent = self
            .previous
            .is_some_and(|previous| previous & OVERLAP == forward >> 2);
        let adjacent = adjacent && (!INCREMENTAL || self.minimum_positions != 0);
        let mut rolling;
        let mut refresh_minimum = !adjacent;
        if adjacent {
            let pos = 6;
            rolling = self.last.expect("previous query has final window");
            rolling = rolling.advance_encoded(
                ((forward >> (2 * (31 - pos))) & 3) as usize,
                ((forward >> (2 * (31 - pos - 23))) & 3) as usize,
                23,
            );
            let incoming = rolling.finish();
            if INCREMENTAL {
                // The outgoing slot becomes the newest hash. Keep tie bits
                // relative to the query, independently of physical storage.
                self.hashes[self.head] = incoming;
                self.head = if self.head == 5 { 0 } else { self.head + 1 };
                let surviving = self.minimum_positions >> 1;
                if incoming < self.minimum {
                    self.minimum = incoming;
                    self.minimum_positions = 1 << 5;
                } else if surviving != 0 {
                    self.minimum_positions = surviving | (u8::from(incoming == self.minimum) << 5);
                } else {
                    refresh_minimum = true;
                }
            } else {
                self.hashes.copy_within(1..6, 0);
                self.hashes[5] = incoming;
            }
        } else {
            self.head = 0;
            rolling =
                RepHashWindow::from_encoded((forward >> 14) & MASK, (reverse >> 2) & MASK, 23);
            for (offset, hash) in self.hashes.iter_mut().enumerate() {
                let pos = offset + 1;
                if offset != 0 {
                    rolling = rolling.advance_encoded(
                        ((forward >> (2 * (31 - pos))) & 3) as usize,
                        ((forward >> (2 * (31 - pos - 23))) & 3) as usize,
                        23,
                    );
                }
                *hash = rolling.finish();
            }
        }
        self.previous = Some(forward);
        self.last = Some(rolling);
        if INCREMENTAL {
            if refresh_minimum {
                self.minimum = self.hashes.iter().copied().min().expect("six windows");
                self.minimum_positions = 0;
                for (offset, &hash) in self.hashes.iter().enumerate() {
                    let relative = if offset >= self.head {
                        offset - self.head
                    } else {
                        offset + 6 - self.head
                    };
                    self.minimum_positions |= u8::from(hash == self.minimum) << relative;
                }
            }
            out.clear();
            // Keep every equal-hash position, in original ascending order.
            // Expiry and unproven overlap refresh all six exact hashes.
            let mut positions = self.minimum_positions;
            while positions != 0 {
                let pos = positions.trailing_zeros() as usize + 1;
                positions &= positions - 1;
                let f = (forward >> (2 * (8 - pos))) & MASK;
                let r = (reverse >> (2 * pos)) & MASK;
                out.push(((f.min(r) << 18).to_le_bytes(), pos));
            }
        } else {
            let best = self.hashes.iter().copied().min().expect("six windows");
            out.clear();
            for (offset, hash) in self.hashes.iter().copied().enumerate() {
                if hash == best {
                    let pos = offset + 1;
                    let f = (forward >> (2 * (8 - pos))) & MASK;
                    let r = (reverse >> (2 * pos)) & MASK;
                    out.push(((f.min(r) << 18).to_le_bytes(), pos));
                }
            }
        }
        true
    }
}

pub(super) fn minimizers_31_23(
    forward: u64,
    reverse: u64,
    out: &mut Vec<([u8; 8], usize)>,
) -> bool {
    const MASK: u64 = (1u64 << 46) - 1;
    let mut rolling =
        RepHashWindow::from_encoded((forward >> 14) & MASK, (reverse >> 2) & MASK, 23);
    let mut hashes = [0u64; 6];
    for (offset, hash) in hashes.iter_mut().enumerate() {
        let pos = offset + 1;
        if offset != 0 {
            let old = ((forward >> (2 * (31 - pos))) & 3) as usize;
            let new = ((forward >> (2 * (31 - pos - 23))) & 3) as usize;
            rolling = rolling.advance_encoded(old, new, 23);
        }
        *hash = rolling.finish();
    }
    let best = hashes.iter().copied().min().expect("six windows");
    out.clear();
    for (offset, hash) in hashes.into_iter().enumerate() {
        if hash == best {
            let pos = offset + 1;
            let f = (forward >> (2 * (8 - pos))) & MASK;
            let r = (reverse >> (2 * pos)) & MASK;
            out.push(((f.min(r) << 18).to_le_bytes(), pos));
        }
    }
    true
}

pub(super) fn minimizers_ranked_for_kmer(
    seq: &[u8],
    g: usize,
    max_hashes: usize,
) -> Option<Vec<([u8; 8], usize)>> {
    if max_hashes == 0 {
        return None;
    }
    let bounds = strict_bounds(seq.len(), g)?;
    let mut all: Vec<(u64, [u8; 8], usize)> = Vec::new();
    for pos in bounds {
        let slice = &seq[pos..pos + g];
        let h = rep_hash(slice)?;
        let bytes = encode_minimizer_rep(slice)?;
        all.push((h, bytes, pos));
    }
    if all.is_empty() {
        return None;
    }
    all.sort_by_key(|a| a.0);
    let mut out = Vec::new();
    let mut seen = 0usize;
    let mut current_hash: Option<u64> = None;
    for (h, bytes, pos) in all {
        if current_hash.map(|v| v != h).unwrap_or(true) {
            seen += 1;
            if seen > max_hashes {
                break;
            }
            current_hash = Some(h);
        }
        out.push((bytes, pos));
    }
    if out.is_empty() { None } else { Some(out) }
}

type MinimizerCandidates = Vec<([u8; 8], usize)>;
type MinhashCandidates = (MinimizerCandidates, Option<([u8; 8], usize)>);

// Bifrost's inclusive neighbor bounds include one more anchor than ordinary
// primary candidates. Preserve that separate bound and every equal-hash tie.
pub(super) fn minhash_primary_for_encoded(
    k: usize,
    g: usize,
    forward: u64,
    reverse: u64,
) -> Option<(u64, MinimizerCandidates)> {
    if k > 32 {
        return None;
    }
    let bounds = bifrost_neighbor_bounds(k, g)?;
    let mask = if g == 0 { 0 } else { u64::MAX >> (64 - 2 * g) };
    let first = bounds.start;
    let mut rolling = RepHashWindow::from_encoded(
        (forward >> (2 * (k - g - first))) & mask,
        (reverse >> (2 * first)) & mask,
        g,
    );
    let mut best = None;
    let mut out = Vec::new();
    for pos in bounds {
        if pos > first {
            rolling = rolling.advance_encoded(
                ((forward >> (2 * (k - pos))) & 3) as usize,
                ((forward >> (2 * (k - pos - g))) & 3) as usize,
                g,
            );
        }
        let hash = rolling.finish();
        if best.is_some_and(|best| hash > best) {
            continue;
        }
        let word = if g == 0 {
            0
        } else {
            let f = (forward >> (2 * (k - g - pos))) & mask;
            let r = (reverse >> (2 * pos)) & mask;
            f.min(r) << (64 - 2 * g)
        };
        if best != Some(hash) {
            out.clear();
            best = Some(hash);
        }
        out.push((word.to_le_bytes(), pos));
    }
    best.map(|best| (best, out))
}

pub(super) fn minhash_primary_for_kmer(seq: &[u8], g: usize) -> Option<(u64, MinimizerCandidates)> {
    let bounds = bifrost_neighbor_bounds(seq.len(), g)?;
    best_minimizers(seq, g, bounds)
}

/// `minhash_next_after_hash` for a packed k-mer.
pub(super) fn minhash_next_for_encoded(
    k: usize,
    g: usize,
    forward: u64,
    reverse: u64,
    after: u64,
) -> Option<(u64, ([u8; 8], usize))> {
    let bounds = bifrost_neighbor_bounds(k, g)?;
    let mask = u64::MAX >> (64 - 2 * g);
    let words = |pos: usize| {
        (
            (forward >> (2 * (k - g - pos))) & mask,
            (reverse >> (2 * pos)) & mask,
        )
    };
    let (f, r) = words(bounds.start);
    let mut rolling = RepHashWindow::from_encoded(f, r, g);
    let mut best: Option<(u64, u64, usize)> = None;
    for pos in bounds {
        if pos > bounds.start {
            rolling = rolling.advance_encoded(
                ((forward >> (2 * (k - pos))) & 3) as usize,
                ((forward >> (2 * (k - pos - g))) & 3) as usize,
                g,
            );
        }
        let hash = rolling.finish();
        if hash <= after || best.is_some_and(|(least, ..)| hash > least) {
            continue;
        }
        let (f, r) = words(pos);
        let word = f.min(r) << (64 - 2 * g);
        // The first of the smallest words that share the hash.
        if best.is_none_or(|(least, other, _)| (hash, word) < (least, other)) {
            best = Some((hash, word, pos));
        }
    }
    best.map(|(hash, word, pos)| (hash, (word.to_le_bytes(), pos)))
}

pub(super) fn minhash_next_after_hash(
    seq: &[u8],
    g: usize,
    min_hash: u64,
) -> Option<(u64, ([u8; 8], usize))> {
    let bounds = bifrost_neighbor_bounds(seq.len(), g)?;
    let mut best_hash: Option<u64> = None;
    let mut best_rep: Option<u64> = None;
    let mut best_bytes: [u8; 8] = [0; 8];
    let mut best_pos: usize = 0;

    for pos in bounds {
        let slice = &seq[pos..pos + g];
        let h = rep_hash(slice)?;
        if h <= min_hash {
            continue;
        }
        let bytes = encode_minimizer_rep(slice)?;
        let rep = u64::from_le_bytes(bytes);
        match best_hash {
            None => {
                best_hash = Some(h);
                best_rep = Some(rep);
                best_bytes = bytes;
                best_pos = pos;
            }
            Some(curr_h) if h < curr_h => {
                best_hash = Some(h);
                best_rep = Some(rep);
                best_bytes = bytes;
                best_pos = pos;
            }
            Some(curr_h) if h == curr_h => {
                // Match Bifrost minHashKmer::compute_min(min_v): on equal hash,
                // choose lexicographically smaller canonical minimizer rep.
                // If rep is identical, keep the first position encountered.
                if let Some(curr_rep) = best_rep
                    && rep < curr_rep
                {
                    best_rep = Some(rep);
                    best_bytes = bytes;
                    best_pos = pos;
                }
            }
            _ => {}
        }
    }

    best_hash.map(|h| (h, (best_bytes, best_pos)))
}

pub(super) fn minhash_candidates_for_kmer(seq: &[u8], g: usize) -> Option<MinhashCandidates> {
    let (min_hash, min_positions) = minhash_primary_for_kmer(seq, g)?;
    let next_min = minhash_next_after_hash(seq, g, min_hash).map(|(_, v)| v);
    Some((min_positions, next_min))
}

// The caller has already validated and encoded the complete query word.
#[inline]
pub(super) fn minimizer_tail_for_encoded(
    k: usize,
    g: usize,
    forward: u64,
    reverse: u64,
) -> Option<([u8; 8], usize)> {
    if k > 32 {
        return None;
    }
    let end = bifrost_neighbor_bounds(k, g)?.last;
    if g == 0 {
        return Some(([0; 8], end));
    }
    let mask = (1u64 << (2 * g)) - 1;
    let f = (forward >> (2 * (k - end - g))) & mask;
    let r = (reverse >> (2 * end)) & mask;
    Some(((f.min(r) << (64 - 2 * g)).to_le_bytes(), end))
}

pub(super) fn minimizer_tail_for_kmer(seq: &[u8], g: usize) -> Option<([u8; 8], usize)> {
    let bounds = bifrost_neighbor_bounds(seq.len(), g)?;
    let end = bounds.last;
    let slice = &seq[end..end + g];
    let bytes = encode_minimizer_rep(slice)?;
    Some((bytes, end))
}

pub(super) fn minimizer_for_kmer_strict(seq: &[u8], g: usize) -> Option<([u8; 8], usize)> {
    let bounds = strict_bounds(seq.len(), g)?;
    let mut best_hash: Option<u64> = None;
    let mut best: Option<([u8; 8], usize)> = None;
    for pos in bounds {
        let slice = &seq[pos..pos + g];
        let h = rep_hash(slice)?;
        let bytes = encode_minimizer_rep(slice)?;
        match best_hash {
            None => {
                best_hash = Some(h);
                best = Some((bytes, pos));
            }
            Some(min) if h < min => {
                best_hash = Some(h);
                best = Some((bytes, pos));
            }
            Some(min) if h == min => {
                if let Some((_, best_pos)) = best
                    && pos < best_pos
                {
                    best = Some((bytes, pos));
                }
            }
            _ => {}
        }
    }
    best
}

pub(super) fn fill_revcomp(seq: &[u8], out: &mut Vec<u8>) -> bool {
    out.clear();
    out.reserve(seq.len());
    for &b in seq.iter().rev() {
        let comp = COMP_BASES[b as usize];
        if comp == 0 {
            return false;
        }
        out.push(comp);
    }
    true
}

#[derive(Clone, Copy)]
struct RepHashWindow {
    forward: u64,
    reverse: u64,
}

impl RepHashWindow {
    #[inline]
    fn from_encoded(fword: u64, rword: u64, g: usize) -> Self {
        if g == 23 {
            let (forward, reverse) = crate::minimizer_hash::paired_state_23(fword);
            return Self { forward, reverse };
        }
        Self {
            forward: grouped_state(fword, g),
            reverse: grouped_state(rword, g),
        }
    }

    #[cfg(test)]
    fn new(seq: &[u8]) -> Option<Self> {
        let mut forward = 0u64;
        let mut reverse = 0u64;
        for (i, &base) in seq.iter().enumerate() {
            let f = HASH_CODES[base as usize];
            let r = HASH_COMP_CODES[seq[seq.len() - i - 1] as usize];
            if f == INVALID_BASE_CODE || r == INVALID_BASE_CODE {
                return None;
            }
            forward = forward.rotate_left(1) ^ REP_HASH_VALS[f as usize];
            reverse = reverse.rotate_left(1) ^ REP_HASH_VALS[r as usize];
        }
        Some(Self { forward, reverse })
    }

    #[inline]
    fn advance_encoded(self, old: usize, new: usize, g: usize) -> Self {
        if g == 0 {
            return self;
        }
        Self {
            forward: self.forward.rotate_left(1) ^ REP_REMOVE_FORWARD[g][old] ^ REP_FORWARD[new],
            reverse: self.reverse.rotate_right(1)
                ^ REP_COMPLEMENT[old].rotate_right(1)
                ^ REP_ADD_REVERSE[g][new],
        }
    }

    #[cfg(test)]
    fn advance(self, old: u8, new: u8, g: usize) -> Option<Self> {
        if g == 0 {
            return Some(self);
        }
        let old_f = HASH_CODES[old as usize];
        let new_f = HASH_CODES[new as usize];
        let old_r = HASH_COMP_CODES[old as usize];
        let new_r = HASH_COMP_CODES[new as usize];
        if [old_f, new_f, old_r, new_r].contains(&INVALID_BASE_CODE) {
            return None;
        }
        Some(Self {
            forward: self.forward.rotate_left(1)
                ^ REP_HASH_VALS[old_f as usize].rotate_left(g as u32)
                ^ REP_HASH_VALS[new_f as usize],
            reverse: self.reverse.rotate_right(1)
                ^ REP_HASH_VALS[old_r as usize].rotate_right(1)
                ^ REP_HASH_VALS[new_r as usize].rotate_left((g - 1) as u32),
        })
    }

    fn finish(self) -> u64 {
        crate::index::bifrost::wyhash16_words(
            self.forward.min(self.reverse),
            self.forward.max(self.reverse),
        )
    }
}

fn rep_hash(seq: &[u8]) -> Option<u64> {
    let mut h = 0u64;
    let mut ht = 0u64;
    let len = seq.len();
    for i in 0..len {
        let f = HASH_CODES[seq[i] as usize];
        if f == INVALID_BASE_CODE {
            return None;
        }
        h = h.rotate_left(1);
        ht = ht.rotate_left(1);
        let r = HASH_COMP_CODES[seq[len - 1 - i] as usize];
        if r == INVALID_BASE_CODE {
            return None;
        }
        h ^= REP_HASH_VALS[f as usize];
        ht ^= REP_HASH_VALS[r as usize];
    }
    let mut hashes = [h, ht];
    if hashes[1] < hashes[0] {
        hashes.swap(0, 1);
    }
    let mut buf = [0u8; 16];
    buf[..8].copy_from_slice(&hashes[0].to_le_bytes());
    buf[8..].copy_from_slice(&hashes[1].to_le_bytes());
    Some(wyhash(&buf, 0))
}

#[cfg(test)]
mod encoded_tests {
    use super::*;

    #[test]
    fn next_minimizers_of_packed_kmers_equal_those_of_text() {
        let mut state = 7u64;
        let mut found = 0;
        for round in 0..4000 {
            // Few different bases give equal hashes at several places.
            let bases = if round % 2 == 0 { 4 } else { 2 };
            let kmer: Vec<u8> = (0..31)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 33) as usize % bases]
                })
                .collect();
            let (forward, reverse) = crate::dna::encode_kmer_pair(&kmer).unwrap();
            let (mut hash, _) = minhash_primary_for_kmer(&kmer, 23).unwrap();
            loop {
                let next = minhash_next_for_encoded(31, 23, forward, reverse, hash);
                assert_eq!(next, minhash_next_after_hash(&kmer, 23, hash));
                let Some((later, _)) = next else { break };
                hash = later;
                found += 1;
            }
        }
        assert!(found > 4000);
    }

    #[test]
    fn common_window_specialization_keeps_every_homopolymer_tie() {
        let seq = [b'A'; 31];
        let (forward, reverse) = crate::pseudoalign::ec::encode_kmer_pair(&seq).unwrap();
        let mut got = Vec::new();
        assert!(minimizers_for_encoded_kmer_into(
            &seq, 23, forward, reverse, &mut got
        ));
        assert_eq!(got, minimizers_for_kmer(&seq, 23).unwrap());
        assert_eq!(
            got.iter().map(|entry| entry.1).collect::<Vec<_>>(),
            vec![1, 2, 3, 4, 5, 6]
        );
    }

    #[test]
    fn rolling_rep_hash_equals_byte_oracle_for_every_window() {
        let seq: Vec<u8> = (0..161)
            .map(|i| b"ACGTacgt"[(i * i + 3 * i + i / 7) % 8])
            .collect();
        for g in 0..=32 {
            let mut window = RepHashWindow::new(&seq[..g]).expect("valid bases");
            for pos in 0..=seq.len() - g {
                if pos > 0 {
                    window = window
                        .advance(seq[pos - 1], seq[pos + g - 1], g)
                        .expect("valid slide");
                }
                let (fword, rword) =
                    crate::pseudoalign::ec::encode_kmer_pair(&seq[pos..pos + g]).unwrap();
                let encoded = RepHashWindow::from_encoded(fword, rword, g);
                assert_eq!(encoded.forward, window.forward, "forward g={g} pos={pos}");
                assert_eq!(encoded.reverse, window.reverse, "reverse g={g} pos={pos}");
                assert_eq!(
                    Some(window.finish()),
                    rep_hash(&seq[pos..pos + g]),
                    "g={g} pos={pos}"
                );
            }
        }
        assert!(RepHashWindow::new(b"ACNT").is_none());
        assert!(
            RepHashWindow::new(b"ACGT")
                .unwrap()
                .advance(b'A', b'N', 4)
                .is_none()
        );
    }

    #[test]
    fn encoded_candidates_preserve_hashes_positions_and_ties() {
        let mut state = 7u64;
        for k in 2..=32 {
            for case in 0..80 {
                let seq: Vec<u8> = (0..k)
                    .map(|_| {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        if case < 8 {
                            b"ACGTacgt"[case]
                        } else {
                            b"ACGTacgt"[(state >> 32) as usize % 8]
                        }
                    })
                    .collect();
                let mut f = 0u64;
                let mut r = 0u64;
                for (i, b) in seq.iter().enumerate() {
                    let code = match b.to_ascii_uppercase() {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        b'T' => 3,
                        _ => unreachable!(),
                    };
                    f = (f << 2) | code;
                    r |= (3 - code) << (2 * i);
                }
                for g in 0..=k {
                    assert_eq!(
                        minimizer_tail_for_encoded(k, g, f, r),
                        minimizer_tail_for_kmer(&seq, g),
                        "tail k={k} g={g} case={case}"
                    );
                    assert_eq!(
                        minhash_primary_for_encoded(k, g, f, r),
                        minhash_primary_for_kmer(&seq, g),
                        "inclusive primary k={k} g={g} case={case}"
                    );
                    let mut old = Vec::new();
                    let mut new = Vec::new();
                    assert_eq!(
                        minimizers_for_kmer_into(&seq, g, &mut old),
                        minimizers_for_encoded_kmer_into(&seq, g, f, r, &mut new)
                    );
                    assert_eq!(old, new, "k={k}, g={g}, case={case}");
                }
            }
        }
    }
}

#[cfg(test)]
mod primary_cursor_tests {
    use super::*;
    #[test]
    fn overlapping_primary_hashes_match_independent_byte_oracle() {
        let mut cursor = PrimaryMinimizerCursor::default();
        let mut bus_cursor = PrimaryMinimizerCursor::default();
        let mut mixed_cursor = PrimaryMinimizerCursor::default();
        let mut mixed_toggle = 0usize;
        let mut state = 17u64;
        for kind in 0..8 {
            let sequence: Vec<u8> = (0..500)
                .map(|i| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    match kind {
                        0 => b'A',
                        1 => b"AT"[i % 2],
                        6 if !(150..250).contains(&i) => b'A',
                        7 => b"AAAACCCCTTTTGGGG"[i % 16],
                        _ => b"ACGT"[(state >> 32) as usize & 3],
                    }
                })
                .collect();
            for step in [1, 2, 7, 31] {
                for window in sequence.windows(31).step_by(step) {
                    let (f, r) = super::super::ec::encode_kmer_pair(window).unwrap();
                    let mut expected = Vec::new();
                    minimizers_for_kmer_into(window, 23, &mut expected);
                    let mut actual = Vec::new();
                    assert!(cursor.fill(f, r, &mut actual));
                    assert_eq!(actual, expected);
                    actual.clear();
                    assert!(bus_cursor.fill_bus(f, r, &mut actual));
                    assert_eq!(actual, expected);
                    actual.clear();
                    mixed_toggle += 1;
                    if mixed_toggle.is_multiple_of(3) {
                        assert!(mixed_cursor.fill(f, r, &mut actual));
                    } else {
                        assert!(mixed_cursor.fill_bus(f, r, &mut actual));
                    }
                    assert_eq!(actual, expected);
                }
            }
        }
    }
}
