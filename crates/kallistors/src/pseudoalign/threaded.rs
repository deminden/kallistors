use std::ops::Range;
use std::sync::Arc;
use std::thread;
use std::time::Instant;

use crossbeam_channel::{Receiver, Sender, bounded};

use super::core::{MatchCacheBudgetScope, ScopedEcPairs, SeenReads};
use super::paired::FragmentLengthSampler;
use super::utils::{EcCountMap, SharedEcPool};
use super::{BifrostIndex, EcCounts, FragmentFilter, PseudoalignOptions, Strand};
use crate::io::{PackedSeqBatch, PackedSeqBatchSource, ReadSource};
use crate::timing::{self, Stage};
use crate::{Error, Result};

mod paired_batches;
use paired_batches::{
    AbortOnDrop, OrderedSampler, PAIRED_SAMPLING_BUFFER_BYTES, PairedBatchBuilder, PairedChunk,
};

fn produce_batches<R: PackedSeqBatchSource>(
    reader: &mut R,
    tx: &Sender<PackedSeqBatch>,
    batch_size: usize,
) -> Result<()> {
    while let Some(batch) = reader.next_packed_seq_batch(batch_size)? {
        if tx.send(batch).is_err() {
            return Ok(());
        }
    }
    Ok(())
}

/// One exact-match table for all workers, with the same total budget as the
/// private tables it replaces, so a k-mer resolved by one worker hits for all.
pub(super) fn shared_match_table(
    entries_per_worker: usize,
    threads: usize,
) -> Result<Option<Arc<super::core::SharedMatchTable>>> {
    if std::env::var_os("KALLISTORS_PRIVATE_MATCH_CACHE").is_some() {
        return Ok(None);
    }
    super::core::SharedMatchTable::new(entries_per_worker.saturating_mul(threads)).map(Some)
}

/// Graph k-mer filter that lets workers reject absent k-mers in one load.
pub(super) fn shared_kmer_filter(
    index: &BifrostIndex,
    threads: usize,
) -> Option<Arc<super::core::KmerFilter>> {
    if std::env::var_os("KALLISTORS_NO_KMER_FILTER").is_some() {
        return None;
    }
    if let Some(filter) = &index.kmer_filter {
        return Some(Arc::clone(filter));
    }
    let start = Instant::now();
    let filter = super::core::KmerFilter::build(index, threads).map(Arc::new);
    if std::env::var_os("KALLISTORS_TIMINGS").is_some() {
        eprintln!(
            "[kmer-filter] built={} in {:.3}s",
            filter.is_some(),
            start.elapsed().as_secs_f64()
        );
    }
    filter
}

/// Runs `produce` on its own thread, feeding batches through a one-slot queue
/// to `consume` on this thread, so input decoding overlaps mapping.
///
/// A producer error is reported ahead of the consumer's: when the producer
/// fails, its queue closes and the consumer sees a short (or mismatched)
/// stream, which is a consequence rather than the cause.
pub(crate) fn with_producer<T, P, C, O>(produce: P, consume: C) -> Result<O>
where
    T: Send,
    P: FnOnce(&Sender<T>) -> Result<()> + Send,
    C: FnOnce(&mut dyn FnMut() -> Result<Option<T>>) -> Result<O>,
{
    thread::scope(|scope| {
        let (tx, rx) = bounded::<T>(1);
        let read_start = Instant::now();
        let producer = scope.spawn(move || produce(&tx));
        let consumed = consume(&mut || Ok(rx.recv().ok()));
        // Disconnect before joining: an early consumer exit can leave the
        // producer blocked in send even though no more batches are needed.
        drop(rx);
        let produced = producer
            .join()
            .unwrap_or_else(|_| Err(Error::InvalidFormat("producer thread panicked".into())));
        timing::add_duration(Stage::FastqReadDecompress, read_start.elapsed());
        produced?;
        consumed
    })
}

pub fn pseudoalign_single_end_bifrost_with_options_threaded<
    R: ReadSource + PackedSeqBatchSource + Send,
>(
    index: &BifrostIndex,
    reader: &mut R,
    strand: Strand,
    filter: Option<FragmentFilter>,
    options: PseudoalignOptions,
    threads: usize,
) -> Result<EcCounts> {
    if threads <= 1 {
        return single_end_pipeline(
            index,
            &mut || reader.next_packed_seq_batch(4_096),
            strand,
            filter,
            options,
            threads,
        );
    }
    with_producer(
        |tx| produce_batches(reader, tx, 4_096),
        |next| single_end_pipeline(index, next, strand, filter, options, threads),
    )
}

/// Single-end mapping over sequence batches in input order, from any source.
pub(crate) fn single_end_pipeline<'index>(
    index: &'index BifrostIndex,
    next: &mut dyn FnMut() -> Result<Option<PackedSeqBatch>>,
    strand: Strand,
    filter: Option<FragmentFilter>,
    options: PseudoalignOptions,
    threads: usize,
) -> Result<EcCounts> {
    let map = |batch: PackedSeqBatch, worker: &mut Worker<'index>| {
        super::single::pseudoalign_single_end_bifrost_batch_into(
            index,
            batch,
            strand,
            filter,
            options,
            &mut worker.counts,
            &mut worker.map,
            &mut worker.pairs,
        );
    };
    if threads <= 1 {
        // The same bias-aware batches and cap semantics without a producer.
        return map_here(index, options, |worker| {
            while let Some(batch) = next()? {
                map(batch, worker);
            }
            Ok(())
        });
    }
    map_on_workers(
        index,
        options,
        threads,
        |batches: Receiver<PackedSeqBatch>, worker| {
            while let Ok(batch) = batches.recv() {
                map(batch, worker);
            }
            Ok(())
        },
        |batches| {
            while let Some(batch) = next()? {
                batches.send(batch).map_err(|_| queue_closed())?;
            }
            Ok(())
        },
    )
}

/// What one thread needs to map batches and count their classes.
struct Worker<'index> {
    pairs: ScopedEcPairs<'index>,
    counts: EcCounts,
    map: EcCountMap,
}

/// Map everything on this thread.
fn map_here<'index>(
    index: &'index BifrostIndex,
    options: PseudoalignOptions,
    map: impl FnOnce(&mut Worker<'index>) -> Result<()>,
) -> Result<EcCounts> {
    let entries = options.match_cache_size.allocation(1)?.entries_per_worker();
    let _cache_budget = MatchCacheBudgetScope::enter(entries)?;
    let mut worker = Worker {
        pairs: ScopedEcPairs::new(index, 1),
        counts: EcCounts::new(options.bias),
        map: EcCountMap::default(),
    };
    map(&mut worker)?;
    super::utils::expand_lists(&mut worker.counts);
    Ok(worker.counts)
}

/// Map on `threads` workers what `feed` sends from this thread, and merge
/// their counts. The error of `feed` is reported ahead of a worker's.
fn map_on_workers<'index, T: Send>(
    index: &'index BifrostIndex,
    options: PseudoalignOptions,
    threads: usize,
    map: impl Fn(Receiver<T>, &mut Worker<'index>) -> Result<()> + Sync,
    feed: impl FnOnce(&Sender<T>) -> Result<()>,
) -> Result<EcCounts> {
    let entries = options
        .match_cache_size
        .allocation(threads)?
        .entries_per_worker();
    let matches = shared_match_table(entries, threads)?;
    let filter = shared_kmer_filter(index, threads);
    let seen = options
        .reuse_repeated_reads
        .then(|| Arc::new(SeenReads::default()));
    let lists = Arc::new(SharedEcPool::default());
    let work = |batches: Receiver<T>| -> WorkerResult {
        let _cache_budget = match &matches {
            Some(table) => MatchCacheBudgetScope::enter_shared(Arc::clone(table), filter.clone())?,
            None => MatchCacheBudgetScope::enter(entries)?,
        };
        let mut worker = Worker {
            pairs: ScopedEcPairs::new(index, threads).with_seen_reads(seen.as_ref(), threads),
            counts: EcCounts::new(options.bias),
            map: EcCountMap::shared(Arc::clone(&lists)),
        };
        map(batches, &mut worker)?;
        let Worker {
            map, mut counts, ..
        } = worker;
        let ids = map.finish_shared(&mut counts);
        Ok((counts, ids))
    };
    let work = &work;
    thread::scope(|scope| {
        // Rendezvous dispatch bounds read storage independently of worker
        // count without dropping or reordering input.
        let (sender, receiver) = bounded::<T>(0);
        let start = Instant::now();
        let handles = (0..threads)
            .map(|_| {
                let batches = receiver.clone();
                scope.spawn(move || work(batches))
            })
            .collect();
        drop(receiver);
        let fed = feed(&sender);
        drop(sender);
        let merged = join_workers(handles, &lists, options.bias);
        timing::add_duration(Stage::Pseudoalign, start.elapsed());
        fed.and(merged)
    })
}

type WorkerResult = Result<(EcCounts, Vec<u32>)>;

fn join_workers(
    handles: Vec<thread::ScopedJoinHandle<'_, WorkerResult>>,
    pool: &SharedEcPool,
    bias: bool,
) -> Result<EcCounts> {
    let threads = handles.len();
    // Join all of them before an error returns.
    let results: Vec<WorkerResult> = handles
        .into_iter()
        .map(|handle| {
            handle
                .join()
                .unwrap_or_else(|_| Err(Error::InvalidFormat("worker thread panicked".into())))
        })
        .collect();
    let workers = results.into_iter().collect::<Result<Vec<_>>>()?;
    let start = Instant::now();
    let mut merged = EcCounts::new(bias);
    super::utils::merge_shared_ec_counts(&mut merged, workers, pool, threads);
    timing::add_duration(Stage::EcMerge, start.elapsed());
    Ok(merged)
}

fn queue_closed() -> Error {
    Error::InvalidFormat("worker queue closed".into())
}

fn mate_mismatch() -> Error {
    Error::InvalidFormat("paired FASTQ length mismatch".into())
}

pub fn pseudoalign_paired_bifrost_with_options_threaded<
    R1: ReadSource + PackedSeqBatchSource + Send,
    R2: ReadSource + PackedSeqBatchSource + Send,
>(
    index: &BifrostIndex,
    reader1: &mut R1,
    reader2: &mut R2,
    strand: Strand,
    options: PseudoalignOptions,
    threads: usize,
) -> Result<EcCounts> {
    // Final-pair diagnostics consume names and qualities and own their budget.
    if threads <= 1 && std::env::var_os("KALLISTORS_PAIRED_FINAL_TRACE").is_some() {
        return super::paired::pseudoalign_paired_bifrost_with_options(
            index, reader1, reader2, strand, options,
        );
    }
    if threads <= 1 {
        // Ordinary mapping parses sequence-only batches without workers.
        return paired_pipeline(
            index,
            &mut || {
                let left = reader1.next_packed_seq_batch(super::BATCH_SIZE / 2)?;
                let right = reader2.next_packed_seq_batch(super::BATCH_SIZE / 2)?;
                match (left, right) {
                    (None, None) => Ok(None),
                    (Some(left), Some(right)) => Ok(Some((left, right))),
                    _ => Err(mate_mismatch()),
                }
            },
            strand,
            options,
            threads,
        );
    }
    // One decoding thread per mate file, zipped batch by batch.
    thread::scope(|scope| {
        let (left_tx, left_rx) = bounded::<PackedSeqBatch>(1);
        let (right_tx, right_rx) = bounded::<PackedSeqBatch>(1);
        let read_start = Instant::now();
        let left = scope.spawn(move || produce_batches(reader1, &left_tx, super::BATCH_SIZE / 2));
        let right = scope.spawn(move || produce_batches(reader2, &right_tx, super::BATCH_SIZE / 2));
        let consumed = paired_pipeline(
            index,
            &mut || match (left_rx.recv().ok(), right_rx.recv().ok()) {
                (None, None) => Ok(None),
                (Some(left), Some(right)) => Ok(Some((left, right))),
                _ => Err(mate_mismatch()),
            },
            strand,
            options,
            threads,
        );
        // Release blocked senders before joining producers after an error.
        drop(left_rx);
        drop(right_rx);
        let mut produced = Ok(());
        for producer in [left, right] {
            let result = producer
                .join()
                .unwrap_or_else(|_| Err(Error::InvalidFormat("producer thread panicked".into())));
            if produced.is_ok() {
                produced = result;
            }
        }
        timing::add_duration(Stage::FastqReadDecompress, read_start.elapsed());
        produced?;
        consumed
    })
}

/// Paired mapping over batches of both mates in input order, from any source.
pub(crate) fn paired_pipeline<'index>(
    index: &'index BifrostIndex,
    next: &mut dyn FnMut() -> Result<Option<(PackedSeqBatch, PackedSeqBatch)>>,
    strand: Strand,
    options: PseudoalignOptions,
    threads: usize,
) -> Result<EcCounts> {
    let samples = options.fragment_length_samples;
    let map = |left: &PackedSeqBatch,
               right: &PackedSeqBatch,
               reads: Range<usize>,
               sampler: &FragmentLengthSampler,
               worker: &mut Worker<'index>| {
        super::paired::pseudoalign_paired_bifrost_batch_into(
            index,
            left,
            right,
            reads,
            strand,
            options,
            &mut worker.counts,
            &mut worker.map,
            (samples != 0).then_some(sampler),
            &mut worker.pairs,
        )
    };
    if threads <= 1 {
        let sampler = FragmentLengthSampler::new(samples);
        return map_here(index, options, |worker| {
            while let Some((left, right)) = next()? {
                if left.len() != right.len() {
                    return Err(mate_mismatch());
                }
                map(&left, &right, 0..left.len(), &sampler, worker)?;
            }
            Ok(())
        });
    }

    let sampler = OrderedSampler::new(samples, threads);
    let sampler = &sampler;
    map_on_workers(
        index,
        options,
        threads,
        |batches: Receiver<(u64, Vec<PairedChunk>)>, worker| {
            // A worker that stops early must not leave others waiting.
            let abort = AbortOnDrop(sampler);
            while let Ok((sequence, chunks)) = batches.recv() {
                // Record this buffer's observations first and wait for its
                // budget afterwards, when earlier buffers are done.
                let recording = samples != 0 && !sampler.finished();
                let local = if recording {
                    FragmentLengthSampler::recording()
                } else {
                    FragmentLengthSampler::new(0)
                };
                for chunk in chunks {
                    map(&chunk.left, &chunk.right, chunk.reads, &local, worker)?;
                }
                let observed = local.take_recorded();
                let budget = if recording {
                    sampler.budget(sequence)
                } else {
                    0
                };
                let kept = budget.min(observed.len());
                super::paired::add_fragment_lengths(&mut worker.counts, &observed[..kept]);
                sampler.complete(sequence, kept);
            }
            std::mem::forget(abort);
            Ok(())
        },
        |batches| {
            let mut sequence = 0;
            let mut send = |batch| {
                sequence += 1;
                batches.send((sequence, batch)).map_err(|_| queue_closed())
            };
            let mut builder = PairedBatchBuilder::default();
            while let Some((left, right)) = next()? {
                let limit = if samples != 0 && !sampler.finished() {
                    PAIRED_SAMPLING_BUFFER_BYTES
                } else {
                    0
                };
                builder
                    .push(left, right, limit)?
                    .into_iter()
                    .try_for_each(&mut send)?;
            }
            builder.finish().map_or(Ok(()), send)
        },
    )
}
