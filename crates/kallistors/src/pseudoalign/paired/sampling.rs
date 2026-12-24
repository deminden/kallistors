//! How many fragment lengths a batch observes, and where they go.

use super::EcCounts;
use crate::pseudoalign::MAX_FRAG_LEN;

/// Fragment-length observation quota for one batch, or for a whole serial run.
/// Threaded paired mapping gives each buffer its own quota from
/// `threaded::OrderedSampler`, which fixes the sampled set for any timing.
pub(crate) struct FragmentLengthSampler {
    pub(super) goal: usize,
    pub(super) observations: std::sync::atomic::AtomicUsize,
    /// When set, observations are collected in read order instead of being
    /// added to the batch's histogram, so the caller can keep a prefix once
    /// its budget is known.
    pub(super) recorded: Option<std::sync::Mutex<Vec<u32>>>,
}

impl FragmentLengthSampler {
    pub(crate) fn new(goal: usize) -> Self {
        Self {
            goal,
            observations: std::sync::atomic::AtomicUsize::new(0),
            recorded: None,
        }
    }

    /// Collect every observation of a batch, in order, with no quota.
    pub(crate) fn recording() -> Self {
        Self {
            goal: usize::MAX,
            observations: std::sync::atomic::AtomicUsize::new(0),
            recorded: Some(std::sync::Mutex::new(Vec::new())),
        }
    }

    pub(crate) fn take_recorded(&self) -> Vec<u32> {
        self.recorded
            .as_ref()
            .map(|recorded| std::mem::take(&mut *recorded.lock().expect("fragment record")))
            .unwrap_or_default()
    }

    pub(crate) fn remaining(&self) -> usize {
        self.goal
            .saturating_sub(self.observations.load(std::sync::atomic::Ordering::Relaxed))
    }

    pub(crate) fn submit(&self, count: usize) {
        self.observations
            .fetch_add(count, std::sync::atomic::Ordering::Relaxed);
    }
}

/// Add recorded fragment lengths, in order, to a worker's histogram.
pub(crate) fn add_fragment_lengths(counts: &mut EcCounts, lengths: &[u32]) {
    if lengths.is_empty() {
        return;
    }
    let mut stats = counts.fragment_length_stats.take().unwrap_or_default();
    let mut hist = counts
        .fragment_length_hist
        .take()
        .unwrap_or_else(|| vec![0u32; MAX_FRAG_LEN as usize]);
    for &length in lengths {
        hist[length as usize] = hist[length as usize].saturating_add(1);
        stats.add(f64::from(length));
    }
    counts.fragment_length_stats = Some(stats);
    counts.fragment_length_hist = Some(hist);
}

#[cfg(test)]
mod fragment_sampling_tests {
    use super::*;

    #[test]
    fn concurrent_batches_use_remaining_goal_and_may_overshoot() {
        let sampler = FragmentLengthSampler::new(10_000);
        sampler.submit(9_700);
        let first = sampler.remaining();
        let concurrent = sampler.remaining();
        assert_eq!(first, 300);
        assert_eq!(concurrent, 300);
        sampler.submit(first);
        assert_eq!(sampler.remaining(), 0);
        sampler.submit(concurrent);
        assert_eq!(
            sampler
                .observations
                .load(std::sync::atomic::Ordering::Relaxed),
            10_300
        );
        assert_eq!(sampler.remaining(), 0);
    }

    #[test]
    fn short_batches_preserve_unused_quota() {
        let sampler = FragmentLengthSampler::new(10_000);
        sampler.submit(12);
        assert_eq!(sampler.remaining(), 9_988);
        sampler.submit(0);
        assert_eq!(sampler.remaining(), 9_988);
    }
}
