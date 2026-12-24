//! Lookups for the first k-mers of upcoming reads.
//!
//! Resolving a k-mer follows a chain of dependent memory accesses: match
//! cache, filter, minimizer table, unitig, EC block. One read at a time each
//! of them stalls. Here every upcoming read takes one step along its chain
//! whenever the scanner finishes a read, so the chains of several reads
//! overlap. A read that goes on behind its first EC block starts a new chain
//! there. A k-mer that is found goes to the match cache, where the scanner
//! finds it; everything else is left to the scanner.

use super::super::super::BifrostIndex;
use super::super::matcher::match_unitig_candidate_encoded_typed;
use super::super::runtime::{
    FastKmerMatch, KmerFilter, MphfLookupCache, block_index_for_position_fast,
    remember_minimizer_bucket,
};
use super::seen::{ReadKey, SeenReads};
use crate::util::prefetch;

/// Steps of the longest chain, and so the number of reads or pairs ahead.
pub(super) const DEPTH: usize = 11;
/// Longest list of positions of which all are requested; longer ones have
/// selectors.
const CANDIDATES: usize = 7;
/// K-mers looked up in the filter at once.
const FILTERED: usize = 16;
/// Match cache flags of the lookup that starts a read or follows a jump.
const FLAGS: u8 = 15;

#[derive(Clone, Copy, Default)]
enum Step {
    #[default]
    Done,
    /// Slot of the read's earlier answer requested.
    Seen {
        key: ReadKey,
        forward: u64,
        reverse: u64,
    },
    /// Match slot and filter block requested.
    Slot(Query),
    /// Filter blocks requested for `count` k-mers from `at` on, behind a read's
    /// start that is not in the graph. `codes` are the last of them.
    Absent {
        at: usize,
        count: usize,
        codes: (u64, u64),
    },
    /// Minimizer rank word requested.
    Rank { key: [u8; 8], query: Query },
    /// The same of the hash function's next level.
    NextRank { key: [u8; 8], query: Query },
    /// Minimizer descriptor requested.
    Bucket {
        key: [u8; 8],
        bucket: usize,
        query: Query,
    },
    /// Positions of a minimizer that has several requested.
    Positions {
        key: [u8; 8],
        bucket: usize,
        query: Query,
    },
    /// Unitig records of the positions requested.
    Unitigs {
        key: [u8; 8],
        bucket: usize,
        query: Query,
    },
    /// Bases of the positions requested.
    Bases {
        key: [u8; 8],
        bucket: usize,
        query: Query,
    },
    /// Fingerprint requested for a k-mer that is left to the scanner.
    Fingerprint { key: [u8; 8], bucket: usize },
    /// Unitig record of a hit requested.
    Hit { hit: FastKmerMatch, read_pos: usize },
    /// EC block record of a hit requested.
    Block { hit: FastKmerMatch, read_pos: usize },
}

/// A k-mer of a read.
#[derive(Clone, Copy)]
struct Query {
    forward: u64,
    reverse: u64,
    read_pos: usize,
    /// Place of its minimizer, if there is only one.
    minimizer: Option<usize>,
}

/// `MATES` reads share one slot of the ring.
pub(super) struct Lookahead<const MATES: usize> {
    ring: [[Step; MATES]; DEPTH],
    /// Bit i: entry i of the ring is not done.
    active: u32,
    keys: [[ReadKey; MATES]; DEPTH],
    /// Batch position of each ring entry.
    at: [usize; DEPTH],
    /// For each read, how many of its first k-mers are not in the graph.
    first: [[usize; MATES]; DEPTH],
    /// K-mers whose filter blocks are requested.
    filtered: [[[u64; FILTERED]; MATES]; DEPTH],
    candidates: Vec<([u8; 8], usize)>,
}

impl<const MATES: usize> Lookahead<MATES> {
    pub(super) fn new() -> Self {
        Self {
            ring: [[Step::Done; MATES]; DEPTH],
            active: 0,
            keys: [[ReadKey::default(); MATES]; DEPTH],
            at: [0; DEPTH],
            first: [[0; MATES]; DEPTH],
            filtered: [[[0; FILTERED]; MATES]; DEPTH],
            candidates: Vec::new(),
        }
    }

    /// Keys of the reads at batch position `at`, if they were started with a
    /// table of earlier answers.
    #[inline]
    pub(super) fn keys(&self, at: usize) -> [ReadKey; MATES] {
        self.keys[at % DEPTH]
    }

    /// Where scans of the reads at batch position `at` can start.
    #[inline]
    pub(super) fn first(&self, at: usize) -> [usize; MATES] {
        self.first[at % DEPTH]
    }

    /// Start the reads at batch position `at`.
    #[inline]
    pub(super) fn start(
        &mut self,
        cache: &MphfLookupCache,
        seen: Option<&SeenReads>,
        at: usize,
        reads: [&[u8]; MATES],
    ) {
        self.at[at % DEPTH] = at;
        self.first[at % DEPTH] = [0; MATES];
        let keys = &mut self.keys[at % DEPTH];
        self.active |= ((1 << MATES) - 1) << (at % DEPTH * MATES);
        self.ring[at % DEPTH] = std::array::from_fn(|mate| {
            let read = reads[mate];
            if let Some(seen) = seen {
                keys[mate] = ReadKey::new(read, mate);
                seen.prefetch(keys[mate]);
            }
            let Some(kmer) = read.first_chunk::<31>() else {
                return Step::Done;
            };
            let Some((forward, reverse)) = crate::dna::encode_kmer_pair(kmer) else {
                return Step::Done;
            };
            if seen.is_some() {
                return Step::Seen {
                    key: keys[mate],
                    forward,
                    reverse,
                };
            }
            cache.prefetch_match_key(forward, forward.min(reverse));
            Step::Slot(Query {
                forward,
                reverse,
                read_pos: 0,
                minimizer: None,
            })
        });
    }

    /// Move every read in flight one step further.
    #[inline]
    pub(super) fn advance<'a>(
        &mut self,
        index: &BifrostIndex,
        cache: &mut MphfLookupCache,
        seen: Option<&SeenReads>,
        reads: impl Fn(usize) -> [&'a [u8]; MATES],
    ) {
        let ring = self.ring.as_flattened_mut();
        let first = self.first.as_flattened_mut();
        let filtered = self.filtered.as_flattened_mut();
        let mut left = self.active;
        while left != 0 {
            let entry = left.trailing_zeros() as usize;
            left &= left - 1;
            let next = match ring[entry] {
                Step::Done => Step::Done,
                Step::Seen {
                    key,
                    forward,
                    reverse,
                } => {
                    if seen.is_some_and(|seen| seen.peek(key)) {
                        Step::Done
                    } else {
                        cache.prefetch_match_key(forward, forward.min(reverse));
                        Step::Slot(Query {
                            forward,
                            reverse,
                            read_pos: 0,
                            minimizer: None,
                        })
                    }
                }
                Step::Slot(query) => {
                    let next = slot(index, cache, &mut self.candidates, query);
                    let canonical = query.forward.min(query.reverse);
                    match &cache.kmer_filter {
                        Some(filter)
                            if matches!(next, Step::Done)
                                && query.read_pos == 0
                                && index.dlist.is_none()
                                && !filter.may_contain(canonical) =>
                        {
                            let read = reads(self.at[entry / MATES])[entry % MATES];
                            let codes = (query.forward, query.reverse);
                            request(filter, read, codes, 1, &mut filtered[entry])
                        }
                        _ => next,
                    }
                }
                Step::Absent { at, count, codes } => {
                    let Some(filter) = &cache.kmer_filter else {
                        unreachable!("only requested from a filter")
                    };
                    let kmers = &mut filtered[entry];
                    let present = kmers[..count].iter().position(|&k| filter.may_contain(k));
                    first[entry] = at + present.unwrap_or(count);
                    let read = reads(self.at[entry / MATES])[entry % MATES];
                    if present.is_some() {
                        query(cache, read, first[entry]).map_or(Step::Done, Step::Slot)
                    } else if count == FILTERED {
                        request(filter, read, codes, first[entry], kmers)
                    } else {
                        Step::Done
                    }
                }
                Step::Rank { key, query } => match index.mphf.lookup_first_level(&key) {
                    Some(bucket) => {
                        let bucket = bucket as usize;
                        index.prefetch_minimizer(bucket);
                        Step::Bucket { key, bucket, query }
                    }
                    None => Step::NextRank { key, query },
                },
                Step::NextRank { key, query } => match index.mphf.lookup(&key) {
                    Some(bucket) => {
                        let bucket = bucket as usize;
                        index.prefetch_minimizer(bucket);
                        Step::Bucket { key, bucket, query }
                    }
                    None => Step::Done,
                },
                Step::Bucket { key, bucket, query } => {
                    let positions = index.minz_positions.get(bucket);
                    match positions.len() {
                        // One position is stored in the descriptor.
                        1 => {
                            index.prefetch_candidates(positions, false);
                            Step::Unitigs { key, bucket, query }
                        }
                        2..=CANDIDATES => {
                            prefetch(&positions[0]);
                            Step::Positions { key, bucket, query }
                        }
                        _ => {
                            if let Some(first) = positions.first() {
                                prefetch(first);
                            }
                            index.prefetch_fingerprint(bucket);
                            Step::Fingerprint { key, bucket }
                        }
                    }
                }
                Step::Positions { key, bucket, query } => {
                    index.prefetch_candidates(index.minz_positions.get(bucket), false);
                    Step::Unitigs { key, bucket, query }
                }
                Step::Unitigs { key, bucket, query } => {
                    index.prefetch_candidates(index.minz_positions.get(bucket), true);
                    Step::Bases { key, bucket, query }
                }
                Step::Bases { key, bucket, query } => {
                    match find(index, index.minz_positions.get(bucket), query) {
                        Some(hit) => {
                            cache.match_put(query.forward, FLAGS, Some(hit));
                            let read = || reads(self.at[entry / MATES])[entry % MATES];
                            block(index, cache, hit, query.read_pos, read)
                        }
                        None => {
                            index.prefetch_fingerprint(bucket);
                            Step::Fingerprint { key, bucket }
                        }
                    }
                }
                Step::Fingerprint { key, bucket } => {
                    remember_minimizer_bucket(index, cache, &key, bucket);
                    Step::Done
                }
                Step::Hit { hit, read_pos } => {
                    index.prefetch_bases(hit.unitig_id, hit.start);
                    if index.flat_ec.blocks_in_nodes() {
                        let read = || reads(self.at[entry / MATES])[entry % MATES];
                        block(index, cache, hit, read_pos, read)
                    } else {
                        index.flat_ec.prefetch_block(hit.unitig_id, hit.block_idx);
                        Step::Block { hit, read_pos }
                    }
                }
                Step::Block { hit, read_pos } => {
                    let read = || reads(self.at[entry / MATES])[entry % MATES];
                    block(index, cache, hit, read_pos, read)
                }
            };
            if matches!(next, Step::Done) {
                self.active &= !(1 << entry);
            }
            ring[entry] = next;
        }
    }
}

/// The match that the scanner would find among these positions, if they need
/// no special treatment.
#[inline]
fn find(index: &BifrostIndex, positions: &[u64], query: Query) -> Option<FastKmerMatch> {
    let minimizer = query.minimizer?;
    let (forward, reverse) = (query.forward, query.reverse);
    let diff = index.k - index.g;
    let (first, second) = if reverse < forward {
        (diff - minimizer, minimizer)
    } else {
        (minimizer, diff - minimizer)
    };
    for &position in positions {
        let (uid, relative, km) = crate::index::bifrost::decode_pos_id(position);
        if km || (position >> 32) as u32 == u32::MAX {
            return None;
        }
        let uid = uid as usize;
        let relative = relative as usize;
        if let Some((start, used_revcomp, matched_relaxed, forward_strand)) =
            match_unitig_candidate_encoded_typed::<true>(
                index, uid, relative, diff, first, second, forward, reverse, true, true, true,
            )
        {
            return Some(FastKmerMatch {
                unitig_id: uid,
                start,
                block_idx: block_index_for_position_fast(index, uid, start)?,
                used_revcomp,
                forward_strand,
                matched_relaxed,
            });
        }
    }
    None
}

/// The hit's block record is here: request its list and where a read that
/// agrees with it goes next.
#[inline]
fn block<'a>(
    index: &BifrostIndex,
    cache: &MphfLookupCache,
    hit: FastKmerMatch,
    read_pos: usize,
    read: impl Fn() -> &'a [u8],
) -> Step {
    let Some((lb, ub)) = index.flat_ec.prefetch_ec(hit.unitig_id, hit.block_idx) else {
        return Step::Done;
    };
    // The scanner compares the read with this end next.
    let end = if hit.forward_strand { ub } else { lb } as usize;
    index.prefetch_bases(hit.unitig_id, end);
    let left = if hit.forward_strand {
        end.saturating_sub(hit.start + 1)
    } else {
        hit.start.saturating_sub(end)
    };
    query(cache, read(), read_pos + left + 1).map_or(Step::Done, Step::Slot)
}

/// Request what is read first for a k-mer of the read.
#[inline]
fn query(cache: &MphfLookupCache, read: &[u8], read_pos: usize) -> Option<Query> {
    let kmer = read.get(read_pos..)?.first_chunk::<31>()?;
    let (forward, reverse) = crate::dna::encode_kmer_pair(kmer)?;
    cache.prefetch_match_key(forward, forward.min(reverse));
    Some(Query {
        forward,
        reverse,
        read_pos,
        minimizer: None,
    })
}

/// Request the filter blocks of the next k-mers of the read.
#[inline]
fn request(
    filter: &KmerFilter,
    read: &[u8],
    mut codes: (u64, u64),
    at: usize,
    kmers: &mut [u64; FILTERED],
) -> Step {
    match filter.request(read, &mut codes, at, kmers) {
        0 => Step::Done,
        count => Step::Absent { at, count, codes },
    }
}

#[inline]
fn slot(
    index: &BifrostIndex,
    cache: &MphfLookupCache,
    candidates: &mut Vec<([u8; 8], usize)>,
    mut query: Query,
) -> Step {
    if let Some(known) = cache.match_peek(query.forward) {
        return match known {
            Some(hit) if hit.unitig_id < index.unitig_count() => {
                index.prefetch_unitig(hit.unitig_id);
                Step::Hit {
                    hit,
                    read_pos: query.read_pos,
                }
            }
            _ => Step::Done,
        };
    }
    let (forward, reverse) = (query.forward, query.reverse);
    if cache
        .kmer_filter
        .as_ref()
        .is_some_and(|filter| !filter.may_contain(forward.min(reverse)))
        || !super::super::super::minimizers::minimizers_31_23(forward, reverse, candidates)
    {
        return Step::Done;
    }
    let Some(&(key, place)) = candidates.first() else {
        return Step::Done;
    };
    query.minimizer = (candidates.len() == 1).then_some(place);
    index.mphf.prefetch_first_level(&key);
    Step::Rank { key, query }
}
