//! Threads that go through many short phases together.
//!
//! An EM round of a large component takes about a millisecond. Handing its
//! work to a pool twice per round lets threads fall asleep in between and
//! waking them takes a noticeable part of that time. A team enters once for
//! many rounds, and its threads wait for each other awake.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// Checks of a waiting thread before it lets others use its processor.
const SPINS: u32 = 4000;

pub(super) struct Barrier {
    members: usize,
    waiting: AtomicUsize,
    epoch: AtomicUsize,
    broken: AtomicBool,
}

/// Keeps the others from waiting for a member that panicked.
pub(super) struct Member<'a>(&'a Barrier);

impl Drop for Member<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.broken.store(true, Ordering::Release);
        }
    }
}

impl Barrier {
    pub(super) fn new(members: usize) -> Self {
        Self {
            members,
            waiting: AtomicUsize::new(0),
            epoch: AtomicUsize::new(0),
            broken: AtomicBool::new(false),
        }
    }

    pub(super) fn join(&self) -> Member<'_> {
        Member(self)
    }
}

impl Member<'_> {
    /// Wait until all members are here. The last one runs `between` first.
    pub(super) fn wait(&self, between: impl FnOnce()) {
        let barrier = self.0;
        let epoch = barrier.epoch.load(Ordering::Acquire);
        if barrier.waiting.fetch_add(1, Ordering::AcqRel) + 1 == barrier.members {
            barrier.waiting.store(0, Ordering::Relaxed);
            between();
            barrier
                .epoch
                .store(epoch.wrapping_add(1), Ordering::Release);
            return;
        }
        let mut spins = 0;
        while barrier.epoch.load(Ordering::Acquire) == epoch {
            assert!(
                !barrier.broken.load(Ordering::Acquire),
                "another member of the team panicked"
            );
            if spins < SPINS {
                spins += 1;
                std::hint::spin_loop();
            } else {
                std::thread::yield_now();
            }
        }
    }
}

#[repr(align(128))]
struct Next(AtomicUsize);

/// Items `0..len`, each given out once until `reset`.
pub(super) struct Claims {
    len: usize,
    next: Vec<Next>,
}

impl Claims {
    pub(super) fn new(len: usize, members: usize) -> Self {
        let next = (0..members).map(|_| Next(AtomicUsize::new(0))).collect();
        Self { len, next }
    }

    pub(super) fn reset(&self) {
        for next in &self.next {
            next.0.store(0, Ordering::Relaxed);
        }
    }

    /// Run the member's own share, which it had before and may have in its
    /// cache, and then what others have not started.
    pub(super) fn each(&self, member: usize, mut run: impl FnMut(usize)) {
        let members = self.next.len();
        for i in 0..members {
            let owner = (member + i) % members;
            let start = self.len * owner / members;
            let end = self.len * (owner + 1) / members;
            loop {
                let item = start + self.next[owner].0.fetch_add(1, Ordering::Relaxed);
                if item >= end {
                    break;
                }
                run(item);
            }
        }
    }
}

/// A slice whose items or parts are used by one member at a time.
pub(super) struct Shared<T> {
    start: *mut T,
    len: usize,
}
// SAFETY: whoever makes a reference promises that it does not conflict.
unsafe impl<T: Send + Sync> Sync for Shared<T> {}

impl<T> Shared<T> {
    pub(super) fn new(values: &mut [T]) -> Self {
        Self {
            start: values.as_mut_ptr(),
            len: values.len(),
        }
    }

    /// Of values that only change through this.
    pub(super) fn of(values: &[T]) -> Self {
        Self {
            start: values.as_ptr().cast_mut(),
            len: values.len(),
        }
    }

    /// # Safety
    /// The slice still exists, and nobody writes to it meanwhile.
    pub(super) unsafe fn all<'a>(&self) -> &'a [T] {
        // SAFETY: the caller's promise.
        unsafe { std::slice::from_raw_parts(self.start, self.len) }
    }

    /// Part `at` of parts of `size` items, the last of which may be shorter.
    ///
    /// # Safety
    /// The slice still exists, and nobody else uses this part meanwhile.
    pub(super) unsafe fn part<'a>(&self, at: usize, size: usize) -> &'a mut [T] {
        let first = at * size;
        assert!(first < self.len);
        // SAFETY: inside the slice; the rest is the caller's promise.
        unsafe { std::slice::from_raw_parts_mut(self.start.add(first), size.min(self.len - first)) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_team_runs_every_item_once_per_phase_and_in_step() {
        for (members, items) in [(1, 5), (3, 2), (4, 64), (5, 33)] {
            let barrier = Barrier::new(members);
            let claims = Claims::new(items, members);
            let mut counts = vec![0u32; items];
            let shared = Shared::new(&mut counts);
            std::thread::scope(|scope| {
                for member in 0..members {
                    let (barrier, claims, shared) = (&barrier, &claims, &shared);
                    scope.spawn(move || {
                        let team = barrier.join();
                        for round in 0..200 {
                            // SAFETY: every item is claimed once per phase.
                            claims.each(member, |item| unsafe { shared.part(item, 1)[0] += 1 });
                            team.wait(|| claims.reset());
                            // SAFETY: nobody writes in this phase.
                            assert!(unsafe { shared.all() }.iter().all(|&n| n == round + 1));
                            team.wait(|| ());
                        }
                    });
                }
            });
            assert!(counts.iter().all(|&n| n == 200));
        }
    }
}
