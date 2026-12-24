//! Batches of read pairs and the order in which they sample fragment lengths.

use crate::Result;
use crate::io::PackedSeqBatch;
use std::ops::Range;
use std::sync::Arc;

// Original kallisto's paired FASTQ buffer holds both sequences and one trailing
// byte per mate. Its sampling quota belongs to that buffer, not a parser chunk.
pub(super) const PAIRED_SAMPLING_BUFFER_BYTES: usize = 1 << 23;

pub(super) struct PairedChunk {
    pub(super) left: Arc<PackedSeqBatch>,
    pub(super) right: Arc<PackedSeqBatch>,
    pub(super) reads: Range<usize>,
}

#[derive(Default)]
pub(super) struct PairedBatchBuilder {
    chunks: Vec<PairedChunk>,
    bytes: usize,
}

impl PairedBatchBuilder {
    pub(super) fn finish(&mut self) -> Option<Vec<PairedChunk>> {
        self.bytes = 0;
        (!self.chunks.is_empty()).then(|| std::mem::take(&mut self.chunks))
    }

    pub(super) fn push(
        &mut self,
        left: PackedSeqBatch,
        right: PackedSeqBatch,
        byte_limit: usize,
    ) -> Result<Vec<Vec<PairedChunk>>> {
        if left.len() != right.len() {
            return Err(super::mate_mismatch());
        }
        let left = Arc::new(left);
        let right = Arc::new(right);
        let mut ready = Vec::new();
        if byte_limit == 0 {
            if let Some(pending) = self.finish() {
                ready.push(pending);
            }
            if !left.is_empty() {
                ready.push(vec![PairedChunk {
                    reads: 0..left.len(),
                    left,
                    right,
                }]);
            }
            return Ok(ready);
        }
        let mut start = 0;
        for i in 0..left.len() {
            let pair_bytes = left.seq(i).len() + right.seq(i).len() + 2;
            // Upstream uses strict '< limit', retaining a boundary pair for
            // the next buffer. Keep parser batches shared when it splits one.
            if self.bytes + pair_bytes >= byte_limit {
                if start < i {
                    self.chunks.push(PairedChunk {
                        left: left.clone(),
                        right: right.clone(),
                        reads: start..i,
                    });
                }
                if let Some(pending) = self.finish() {
                    ready.push(pending);
                }
                start = i;
            }
            self.bytes += pair_bytes;
            // An oversized pair must still make progress rather than leaving
            // an empty buffer loop. It becomes a single-pair batch.
            if pair_bytes >= byte_limit {
                self.chunks.push(PairedChunk {
                    left: left.clone(),
                    right: right.clone(),
                    reads: i..i + 1,
                });
                ready.push(self.finish().expect("oversized pair is nonempty"));
                start = i + 1;
            }
        }
        if start < left.len() {
            self.chunks.push(PairedChunk {
                reads: start..left.len(),
                left,
                right,
            });
        }
        Ok(ready)
    }
}

/// Fragment-length sampling budget for numbered paired buffers, independent of
/// thread timing.
///
/// Workers take buffers in input order. Buffer `i` (1-based) may record up to
/// `goal - observations(buffers 1..=i - lag)` observations, where `lag` is the
/// worker count: the budget a worker sees when the `lag - 1` buffers handed
/// out just before its own are still running, which is how a shared,
/// submit-on-finish counter behaves when workers run at the same speed. Making
/// that dependency explicit fixes the sampled set for any timing; a worker
/// only ever waits for strictly earlier buffers, so the wait always ends.
pub(super) struct OrderedSampler {
    goal: usize,
    lag: u64,
    state: std::sync::Mutex<OrderedSamplerState>,
    ready: std::sync::Condvar,
    /// First buffer known to have a zero budget; every later one has too.
    finished_from: std::sync::atomic::AtomicU64,
}

struct OrderedSamplerState {
    /// `prefix[n]`: observations recorded by buffers `1..=n`, for the
    /// contiguous run of completed buffers.
    prefix: Vec<usize>,
    /// Completed buffers beyond that run.
    pending: std::collections::BTreeMap<u64, usize>,
    aborted: bool,
}

impl OrderedSampler {
    pub(super) fn new(goal: usize, lag: usize) -> Self {
        Self {
            goal,
            lag: lag.max(1) as u64,
            state: std::sync::Mutex::new(OrderedSamplerState {
                prefix: vec![0],
                pending: std::collections::BTreeMap::new(),
                aborted: false,
            }),
            ready: std::sync::Condvar::new(),
            finished_from: std::sync::atomic::AtomicU64::new(if goal == 0 { 0 } else { u64::MAX }),
        }
    }

    /// Whether every buffer handed out from now on has a zero budget.
    pub(super) fn finished(&self) -> bool {
        self.finished_from
            .load(std::sync::atomic::Ordering::Acquire)
            != u64::MAX
    }

    pub(super) fn budget(&self, sequence: u64) -> usize {
        // Budgets only shrink with the sequence number, but an earlier buffer
        // can still be finishing after a later one found its budget empty.
        if sequence
            >= self
                .finished_from
                .load(std::sync::atomic::Ordering::Acquire)
        {
            return 0;
        }
        if sequence <= self.lag {
            return self.goal;
        }
        let needed = (sequence - self.lag) as usize;
        let mut state = self.state.lock().expect("fragment sampler");
        while state.prefix.len() <= needed && !state.aborted {
            state = self.ready.wait(state).expect("fragment sampler");
        }
        if state.aborted {
            return 0;
        }
        let budget = self.goal.saturating_sub(state.prefix[needed]);
        if budget == 0 {
            // Prefix sums only grow, so no later buffer can sample either.
            self.finished_from
                .fetch_min(sequence, std::sync::atomic::Ordering::AcqRel);
        }
        budget
    }

    pub(super) fn complete(&self, sequence: u64, observations: usize) {
        let mut state = self.state.lock().expect("fragment sampler");
        state.pending.insert(sequence, observations);
        loop {
            let next = state.prefix.len() as u64;
            let Some(observed) = state.pending.remove(&next) else {
                break;
            };
            let total = state.prefix[state.prefix.len() - 1] + observed;
            state.prefix.push(total);
        }
        drop(state);
        self.ready.notify_all();
    }

    fn abort(&self) {
        self.state.lock().expect("fragment sampler").aborted = true;
        self.ready.notify_all();
    }
}

pub(super) struct AbortOnDrop<'a>(pub(super) &'a OrderedSampler);

impl Drop for AbortOnDrop<'_> {
    fn drop(&mut self) {
        self.0.abort();
    }
}

#[cfg(test)]
mod paired_batch_tests {
    use super::*;
    use crate::io::{FastqReader, PackedSeqBatchSource};
    use std::io::Cursor;

    fn packed(lengths: &[usize]) -> PackedSeqBatch {
        let mut fastq = String::new();
        for (i, &length) in lengths.iter().enumerate() {
            fastq.push_str(&format!(
                "@{i}\n{}\n+\n{}\n",
                "A".repeat(length),
                "I".repeat(length)
            ));
        }
        FastqReader::new(Cursor::new(fastq))
            .next_packed_seq_batch(lengths.len())
            .unwrap()
            .unwrap()
    }

    fn lengths(jobs: Vec<Vec<PairedChunk>>) -> Vec<Vec<(usize, usize)>> {
        jobs.into_iter()
            .map(|chunks| {
                chunks
                    .into_iter()
                    .flat_map(|chunk| {
                        chunk
                            .reads
                            .map(move |i| (chunk.left.seq(i).len(), chunk.right.seq(i).len()))
                    })
                    .collect()
            })
            .collect()
    }

    #[test]
    fn paired_sampling_buffers_span_parser_chunks_and_use_both_mate_lengths() {
        let mut builder = PairedBatchBuilder::default();
        assert!(
            builder
                .push(packed(&[10, 20]), packed(&[5, 7]), 100)
                .unwrap()
                .is_empty()
        );
        // First two pairs cost 17 + 29 = 46 bytes. The next costs 54,
        // so exactly 100 fails upstream's strict buffer bound.
        let mut jobs = builder
            .push(packed(&[30, 3]), packed(&[22, 4]), 100)
            .unwrap();
        jobs.push(builder.finish().unwrap());
        assert_eq!(
            lengths(jobs),
            vec![vec![(10, 5), (20, 7)], vec![(30, 22), (3, 4)]]
        );
    }

    #[test]
    fn paired_sampling_buffers_split_one_parser_chunk_without_losing_pairs() {
        let mut builder = PairedBatchBuilder::default();
        let mut jobs = builder
            .push(packed(&[10; 5]), packed(&[10; 5]), 50)
            .unwrap();
        jobs.push(builder.finish().unwrap());
        assert_eq!(
            lengths(jobs),
            vec![vec![(10, 10); 2], vec![(10, 10); 2], vec![(10, 10)]]
        );
        assert!(builder.finish().is_none());
    }

    #[test]
    fn ending_sampling_flushes_pending_reads_before_normal_work() {
        let mut builder = PairedBatchBuilder::default();
        assert!(
            builder
                .push(packed(&[10]), packed(&[12]), 100)
                .unwrap()
                .is_empty()
        );
        let jobs = builder.push(packed(&[20]), packed(&[22]), 0).unwrap();
        assert_eq!(lengths(jobs), vec![vec![(10, 12)], vec![(20, 22)]]);
        assert!(builder.finish().is_none());
    }

    #[test]
    fn oversized_pairs_progress_and_mate_count_errors_are_preserved() {
        let mut builder = PairedBatchBuilder::default();
        let mut jobs = builder
            .push(packed(&[100, 3]), packed(&[100, 4]), 100)
            .unwrap();
        jobs.push(builder.finish().unwrap());
        assert_eq!(lengths(jobs), vec![vec![(100, 100)], vec![(3, 4)]]);
        assert!(builder.push(packed(&[1]), packed(&[1, 2]), 100).is_err());
    }
}

#[cfg(test)]
mod ordered_sampler_tests {
    use super::OrderedSampler;

    /// Budget each buffer gets from the lag rule, computed sequentially.
    fn expected(goal: usize, lag: usize, observed: &[usize]) -> Vec<usize> {
        let mut prefix = vec![0];
        let mut budgets = Vec::new();
        for (index, &available) in observed.iter().enumerate() {
            let budget = if index < lag {
                goal
            } else {
                goal.saturating_sub(prefix[index + 1 - lag])
            };
            budgets.push(budget);
            prefix.push(prefix[index] + budget.min(available));
        }
        budgets
    }

    #[test]
    fn budgets_follow_the_lag_rule_for_any_completion_order() {
        let observed: Vec<usize> = (0..60).map(|i| 200 + (i * 37) % 120).collect();
        for workers in [1usize, 3, 8] {
            let want = expected(10_000, workers, &observed);
            let sampler = OrderedSampler::new(10_000, workers);
            let next = std::sync::atomic::AtomicUsize::new(0);
            let got: Vec<std::sync::atomic::AtomicUsize> =
                (0..observed.len()).map(|_| Default::default()).collect();
            std::thread::scope(|scope| {
                for worker in 0..workers {
                    let (sampler, next, got, observed) = (&sampler, &next, &got, &observed);
                    scope.spawn(move || {
                        loop {
                            let index = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                            let Some(&available) = observed.get(index) else {
                                break;
                            };
                            // Stagger completions so later buffers often finish first.
                            std::thread::sleep(std::time::Duration::from_micros(
                                ((index * 7 + worker * 13) % 5) as u64 * 50,
                            ));
                            let budget = sampler.budget(index as u64 + 1);
                            got[index].store(budget, std::sync::atomic::Ordering::SeqCst);
                            sampler.complete(index as u64 + 1, budget.min(available));
                        }
                    });
                }
            });
            let got: Vec<usize> = got
                .iter()
                .map(|value| value.load(std::sync::atomic::Ordering::SeqCst))
                .collect();
            assert_eq!(got, want, "workers={workers}");
            assert!(sampler.finished());
        }
    }

    #[test]
    fn an_earlier_buffer_finishing_late_keeps_its_budget() {
        let sampler = OrderedSampler::new(10, 1);
        assert_eq!(sampler.budget(1), 10);
        sampler.complete(1, 4);
        // Buffer 3 cannot start until buffer 2 completes, so compute buffer 2 first.
        assert_eq!(sampler.budget(2), 6);
        sampler.complete(2, 6);
        assert_eq!(sampler.budget(3), 0);
        // A late query for an earlier buffer still sees its real budget.
        let late = OrderedSampler::new(10, 2);
        late.complete(1, 10);
        assert_eq!(late.budget(3), 0);
        assert_eq!(late.budget(2), 10);
    }
}
