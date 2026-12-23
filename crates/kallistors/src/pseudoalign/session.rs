//! Shared lookup state for callers that map reads one at a time on their own threads.

use std::borrow::Cow;
use std::marker::PhantomData;
use std::sync::Arc;

use super::core::{KmerFilter, SharedMatchTable, ensure_cache_context, with_mphf_lookup_cache};
use super::{BifrostIndex, MatchCacheSize, PseudoalignOptions, Strand};
use crate::Result;

type SharedState = (Option<Arc<SharedMatchTable>>, Option<Arc<KmerFilter>>);

/// The exact-match cache and graph k-mer filter that the threaded pipelines share between
/// their workers, for callers that keep each read's equivalence class instead of counts.
///
/// Create one session per index and run, then one [`MappingWorker`] for each batch on the
/// thread that maps it. Answers are the same as without a session.
///
/// ```no_run
/// use kallistors::pseudoalign::{
///     MappingSession, MatchCacheSize, PseudoalignOptions, Strand,
///     build_bifrost_index_quant_packed_threaded,
/// };
/// # fn main() -> kallistors::Result<()> {
/// let index = build_bifrost_index_quant_packed_threaded("graph.idx".as_ref(), 8)?;
/// let session = MappingSession::new(&index, 8, MatchCacheSize::AUTO)?;
/// let batch: Vec<&[u8]> = vec![];
/// let worker = session.worker();
/// for (i, read) in batch.iter().enumerate() {
///     if let Some(next) = batch.get(i + 2) {
///         worker.prefetch(next);
///     }
///     let ec = worker.ec(read, Strand::Unstranded, PseudoalignOptions::default());
/// }
/// # Ok(())
/// # }
/// ```
pub struct MappingSession<'index> {
    index: &'index BifrostIndex,
    matches: Option<Arc<SharedMatchTable>>,
    filter: Option<Arc<KmerFilter>>,
    prefetch: bool,
}

impl<'index> MappingSession<'index> {
    /// `cache` is the total match-cache allowance; pages are touched only as k-mers fill it.
    /// Building the k-mer filter uses `threads` workers unless the loader already built it.
    pub fn new(index: &'index BifrostIndex, threads: usize, cache: MatchCacheSize) -> Result<Self> {
        let threads = threads.max(1);
        let entries = cache.allocation(threads)?.entries_per_worker();
        let matches = super::threaded::shared_match_table(entries, threads)?;
        Ok(Self {
            index,
            prefetch: index.k == 31
                && matches
                    .as_ref()
                    .is_some_and(|table| table.len() >= (1 << 21)),
            matches,
            filter: super::threaded::shared_kmer_filter(index, threads),
        })
    }

    /// Use the session on the current thread until the worker is dropped. This only installs
    /// two reference-counted pointers, so a worker per batch is cheap.
    pub fn worker(&self) -> MappingWorker<'_, 'index> {
        // First, so that caches of another index are gone before the shared table is visible.
        ensure_cache_context(self.index);
        let previous = with_mphf_lookup_cache(|cache| {
            cache.replace_shared(self.matches.clone(), self.filter.clone())
        });
        MappingWorker {
            session: self,
            previous: Some(previous),
            thread_bound: PhantomData,
        }
    }
}

/// A [`MappingSession`] installed on the current thread.
pub struct MappingWorker<'session, 'index> {
    session: &'session MappingSession<'index>,
    previous: Option<SharedState>,
    // The state lives in thread-local storage, so a worker must stay on its thread.
    thread_bound: PhantomData<*const ()>,
}

impl<'index> MappingWorker<'_, 'index> {
    /// [`ec_for_sequence_bifrost_counting`](super::ec_for_sequence_bifrost_counting) with the
    /// session's index and shared state.
    #[inline]
    pub fn ec(
        &self,
        seq: &[u8],
        strand: Strand,
        options: PseudoalignOptions,
    ) -> Option<Cow<'index, [u32]>> {
        super::ec_for_sequence_bifrost_counting(self.session.index, seq, strand, options)
    }

    /// Hint the cache slots that mapping `seq` probes first. Best called about two reads ahead.
    #[inline]
    pub fn prefetch(&self, seq: &[u8]) {
        if self.session.prefetch {
            with_mphf_lookup_cache(|cache| cache.prefetch_match_word_ends(seq));
        }
    }
}

impl Drop for MappingWorker<'_, '_> {
    fn drop(&mut self) {
        if let Some((matches, filter)) = self.previous.take() {
            with_mphf_lookup_cache(|cache| cache.replace_shared(matches, filter));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(state: &mut u64, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(*state >> 32) as usize & 3]
            })
            .collect()
    }

    fn index(dir: &std::path::Path, name: &str, records: &[Vec<u8>]) -> BifrostIndex {
        let fasta = dir.join(format!("{name}.fa"));
        let path = dir.join(format!("{name}.idx"));
        let text: String = records
            .iter()
            .enumerate()
            .map(|(i, s)| format!(">{name}{i}\n{}\n", std::str::from_utf8(s).unwrap()))
            .collect();
        std::fs::write(&fasta, text).unwrap();
        crate::index::build_index(&path, &[fasta], crate::index::IndexBuildOptions::default())
            .unwrap();
        super::super::build_bifrost_index_quant_packed_threaded(&path, 2).unwrap()
    }

    #[test]
    fn workers_agree_with_plain_mapping_on_every_thread_and_across_indexes() {
        let dir = tempfile::tempdir().unwrap();
        let mut state = 7u64;
        let shared = random(&mut state, 300);
        let make = |state: &mut u64, at: usize| {
            let mut s = random(state, 600);
            s[at..at + 300].copy_from_slice(&shared);
            s
        };
        let first = [
            make(&mut state, 0),
            make(&mut state, 200),
            random(&mut state, 500),
        ];
        // The second index holds the shared stretch in another transcript order.
        let second = [random(&mut state, 500), make(&mut state, 100)];
        let (a, b) = (
            index(dir.path(), "a", &first),
            index(dir.path(), "b", &second),
        );
        let mut reads = Vec::new();
        for s in first.iter().chain(&second) {
            for start in (0..s.len() - 100).step_by(17) {
                let mut read = s[start..start + 100].to_vec();
                if start % 3 == 0 {
                    read[50] = if read[50] == b'A' { b'C' } else { b'A' };
                }
                if start % 5 == 0 {
                    read = crate::util::reverse_complement(&read);
                }
                reads.push(read);
            }
        }
        reads.push(random(&mut state, 100));
        reads.push(vec![b'A'; 20]);
        let options = PseudoalignOptions::default();
        let plain = |index, read: &[u8]| {
            super::super::ec_for_sequence_bifrost_counting(index, read, Strand::Unstranded, options)
                .map(Cow::into_owned)
        };
        let expected: Vec<_> = reads.iter().map(|r| (plain(&a, r), plain(&b, r))).collect();
        assert!(
            expected
                .iter()
                .any(|e| e.0.as_ref().is_some_and(|ec| ec.len() == 2))
        );
        assert!(expected.iter().any(|e| e.0 != e.1));

        let (sa, sb) = (
            MappingSession::new(&a, 4, MatchCacheSize::AUTO).unwrap(),
            MappingSession::new(&b, 4, MatchCacheSize::AUTO).unwrap(),
        );
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| {
                    for _ in 0..2 {
                        for (chunk, wanted) in reads.chunks(7).zip(expected.chunks(7)) {
                            let map = |session: &MappingSession, read: &[u8]| {
                                let worker = session.worker();
                                worker.prefetch(read);
                                worker
                                    .ec(read, Strand::Unstranded, options)
                                    .map(Cow::into_owned)
                            };
                            for (read, want) in chunk.iter().zip(wanted) {
                                assert_eq!(map(&sa, read), want.0);
                                assert_eq!(map(&sb, read), want.1);
                                // Another index while a worker is live, then the first again.
                                let worker = sa.worker();
                                assert_eq!(plain(&b, read), want.1);
                                let again = worker.ec(read, Strand::Unstranded, options);
                                assert_eq!(again.map(Cow::into_owned), want.0);
                            }
                        }
                    }
                });
            }
        });
        // Nothing stays installed on this thread.
        drop(sa.worker());
        with_mphf_lookup_cache(|cache| assert!(!cache.has_shared()));
    }
}
