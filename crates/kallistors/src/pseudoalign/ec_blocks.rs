//! Intersection of ascending transcript lists, four by four.
//!
//! A scalar merge waits for each comparison before it knows what to load
//! next. Here four transcripts of one list are compared with four of the
//! other at once, and one comparison moves on by four or eight.

/// Four transcripts in a register.
trait Four: Copy {
    /// # Safety
    /// `from` must be readable for four values.
    unsafe fn load(from: *const u32) -> Self;
    /// Bit `i`: lane `i` occurs anywhere in `other`.
    unsafe fn found_in(self, other: Self) -> usize;
    /// Bit `i`: lane `i` equals lane `i` of `other`.
    unsafe fn equal(self, other: Self) -> usize;
    /// Store the lanes of `mask` first, then unspecified ones.
    ///
    /// # Safety
    /// `to` must be writable for four values.
    unsafe fn store_selected(self, mask: usize, to: *mut u32);
}

/// Byte shuffles that move the lanes of a mask to the front.
static SELECT: [[u8; 16]; 16] = {
    let mut table = [[0u8; 16]; 16];
    let mut mask = 0;
    while mask < 16 {
        let (mut lane, mut to) = (0, 0);
        while lane < 4 {
            if mask >> lane & 1 == 1 {
                let mut byte = 0;
                while byte < 4 {
                    table[mask][to * 4 + byte] = (lane * 4 + byte) as u8;
                    byte += 1;
                }
                to += 1;
            }
            lane += 1;
        }
        mask += 1;
    }
    table
};

#[cfg(target_arch = "aarch64")]
mod lanes {
    use super::{Four, SELECT};
    use std::arch::aarch64::*;

    #[derive(Clone, Copy)]
    pub(super) struct Lanes(uint32x4_t);

    // SAFETY of every block: NEON is baseline on AArch64; the pointers are
    // covered by the trait's contract.
    impl Four for Lanes {
        #[inline(always)]
        unsafe fn load(from: *const u32) -> Self {
            unsafe { Self(vld1q_u32(from)) }
        }
        #[inline(always)]
        unsafe fn found_in(self, other: Self) -> usize {
            unsafe {
                let (a, b) = (self.0, other.0);
                let near = vorrq_u32(vceqq_u32(a, b), vceqq_u32(a, vextq_u32::<1>(b, b)));
                let far = vorrq_u32(
                    vceqq_u32(a, vextq_u32::<2>(b, b)),
                    vceqq_u32(a, vextq_u32::<3>(b, b)),
                );
                bits(vorrq_u32(near, far))
            }
        }
        #[inline(always)]
        unsafe fn equal(self, other: Self) -> usize {
            unsafe { bits(vceqq_u32(self.0, other.0)) }
        }
        #[inline(always)]
        unsafe fn store_selected(self, mask: usize, to: *mut u32) {
            unsafe {
                let order = vld1q_u8(SELECT[mask & 15].as_ptr());
                vst1q_u8(to.cast(), vqtbl1q_u8(vreinterpretq_u8_u32(self.0), order));
            }
        }
    }

    #[inline(always)]
    unsafe fn bits(mask: uint32x4_t) -> usize {
        const WEIGHTS: [u32; 4] = [1, 2, 4, 8];
        unsafe { vaddvq_u32(vandq_u32(mask, vld1q_u32(WEIGHTS.as_ptr()))) as usize }
    }
}

#[cfg(target_arch = "x86_64")]
mod lanes {
    use super::{Four, SELECT};
    use std::arch::x86_64::*;

    #[derive(Clone, Copy)]
    pub(super) struct Lanes(__m128i);

    // SAFETY of every block: the only caller runs with SSSE3 enabled; the
    // pointers are covered by the trait's contract.
    impl Four for Lanes {
        #[inline(always)]
        unsafe fn load(from: *const u32) -> Self {
            unsafe { Self(_mm_loadu_si128(from.cast())) }
        }
        #[inline(always)]
        unsafe fn found_in(self, other: Self) -> usize {
            unsafe {
                let (a, b) = (self.0, other.0);
                let near = _mm_or_si128(
                    _mm_cmpeq_epi32(a, b),
                    _mm_cmpeq_epi32(a, _mm_shuffle_epi32::<0b00_11_10_01>(b)),
                );
                let far = _mm_or_si128(
                    _mm_cmpeq_epi32(a, _mm_shuffle_epi32::<0b01_00_11_10>(b)),
                    _mm_cmpeq_epi32(a, _mm_shuffle_epi32::<0b10_01_00_11>(b)),
                );
                _mm_movemask_ps(_mm_castsi128_ps(_mm_or_si128(near, far))) as usize
            }
        }
        #[inline(always)]
        unsafe fn equal(self, other: Self) -> usize {
            unsafe { _mm_movemask_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(self.0, other.0))) as usize }
        }
        #[inline(always)]
        unsafe fn store_selected(self, mask: usize, to: *mut u32) {
            unsafe {
                let order = _mm_loadu_si128(SELECT[mask & 15].as_ptr().cast());
                _mm_storeu_si128(to.cast(), _mm_shuffle_epi8(self.0, order));
            }
        }
    }
}

/// Values passed at once while one list lags behind the other.
const SKIP: usize = 16;

/// Write the multiset intersection of two ascending lists to `out` and return
/// its length.
///
/// # Safety
/// `a` and `b` must be readable for their lengths and `out` writable for the
/// length of `a`. `out` may be `a` itself; no other overlap is allowed.
#[inline(always)]
unsafe fn intersect<L: Four>(
    a: (*const u32, usize),
    b: (*const u32, usize),
    out: *mut u32,
) -> usize {
    let ((a, a_len), (b, b_len)) = (a, b);
    let (mut i, mut j, mut written) = (0, 0, 0);
    // SAFETY: every load ends at most at `i + 5 <= a_len` or `j + 5 <= b_len`.
    // A block of `a` is written when it is left behind, so `written <= i` and
    // the store ends at `i + 4 <= a_len` at the latest. When `out` is `a`, it
    // only covers blocks that are done.
    unsafe {
        if a_len >= 5 && b_len >= 5 {
            let mut block = L::load(a);
            let mut last = *a.add(3);
            let mut repeats = block.equal(L::load(a.add(1)));
            // Lanes of `block` that occurred in `b` so far.
            let mut found = 0;
            loop {
                // Pass stretches that cannot match without comparing lanes.
                while j + SKIP + 5 <= b_len && *b.add(j + SKIP - 1) < *a.add(i) {
                    j += SKIP;
                }
                if found == 0 && i + SKIP + 5 <= a_len && *a.add(i + SKIP - 1) < *b.add(j) {
                    while i + SKIP + 5 <= a_len && *a.add(i + SKIP - 1) < *b.add(j) {
                        i += SKIP;
                    }
                    block = L::load(a.add(i));
                    last = *a.add(i + 3);
                    repeats = block.equal(L::load(a.add(i + 1)));
                }
                let other = L::load(b.add(j));
                let other_last = *b.add(j + 3);
                // Equal neighbours need the scalar pairing of repeats.
                if repeats | other.equal(L::load(b.add(j + 1))) != 0 {
                    break;
                }
                found |= block.found_in(other);
                j += usize::from(other_last <= last) * 4;
                if last <= other_last {
                    block.store_selected(found, out.add(written));
                    written += found.count_ones() as usize;
                    found = 0;
                    i += 4;
                    if i + 5 > a_len {
                        break;
                    }
                    block = L::load(a.add(i));
                    last = *a.add(i + 3);
                    repeats = block.equal(L::load(a.add(i + 1)));
                }
                if j + 5 > b_len {
                    break;
                }
            }
            // Left with a block that is still open: move its matches. The rest
            // of `b` exceeds them, so the scalar loop starts after the last.
            for lane in 0..4 {
                if found >> lane & 1 == 1 {
                    *out.add(written) = *a.add(i + lane);
                    written += 1;
                }
            }
            i += (usize::BITS - found.leading_zeros()) as usize;
        }
        while i < a_len && j < b_len {
            let (x, y) = (*a.add(i), *b.add(j));
            // `written <= i` still holds, as above.
            *out.add(written) = x;
            written += usize::from(x == y);
            i += usize::from(x <= y);
            j += usize::from(y <= x);
        }
    }
    written
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "ssse3,popcnt")]
unsafe fn intersect_ssse3(a: (*const u32, usize), b: (*const u32, usize), out: *mut u32) -> usize {
    // SAFETY: the caller's contract is the same.
    unsafe { intersect::<lanes::Lanes>(a, b, out) }
}

/// See [`intersect`]; `None` where the processor lacks the instructions.
#[inline]
unsafe fn dispatch(a: (*const u32, usize), b: (*const u32, usize), out: *mut u32) -> Option<usize> {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: the caller's contract is the same.
    return Some(unsafe { intersect::<lanes::Lanes>(a, b, out) });
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("ssse3") && is_x86_feature_detected!("popcnt") {
        // SAFETY: as above, with both features present.
        return Some(unsafe { intersect_ssse3(a, b, out) });
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let _ = (a, b, out);
        None
    }
}

/// Replace `a[from..]` by its intersection with `b`; false if unsupported here.
#[inline]
pub(super) fn intersect_tail(a: &mut Vec<u32>, from: usize, b: &[u32]) -> bool {
    let tail = &mut a[from..];
    let (start, len) = (tail.as_mut_ptr(), tail.len());
    // SAFETY: `start` is valid for `len` values and `b` cannot overlap them.
    match unsafe { dispatch((start, len), (b.as_ptr(), b.len()), start) } {
        Some(written) => {
            a.truncate(from + written);
            true
        }
        None => false,
    }
}

/// Fill the empty `out` with the intersection; false if unsupported here.
#[inline]
pub(super) fn intersect_into(a: &[u32], b: &[u32], out: &mut Vec<u32>) -> bool {
    debug_assert!(out.is_empty());
    out.reserve(a.len());
    // SAFETY: `out` has room for `a.len()` values and is exclusively borrowed.
    match unsafe {
        dispatch(
            (a.as_ptr(), a.len()),
            (b.as_ptr(), b.len()),
            out.as_mut_ptr(),
        )
    } {
        Some(written) => {
            // SAFETY: that many values were written.
            unsafe { out.set_len(written) };
            true
        }
        None => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_match_a_multiset_oracle() {
        let mut state = 5u64;
        let mut next = |n: u64| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 33) % n) as u32
        };
        for round in 0..20_000 {
            let range = 1 + u64::from(next(900));
            let repeats = round % 4 == 0;
            let mut list = |longest: u64| {
                let mut list: Vec<u32> = (0..next(longest)).map(|_| next(range)).collect();
                list.sort_unstable();
                if !repeats {
                    list.dedup();
                }
                list
            };
            let (a, b) = match round % 3 {
                0 => (list(70), list(90)),
                1 => (list(12), list(400)),
                _ => (list(400), list(12)),
            };
            let mut left = b.clone();
            let expected: Vec<u32> = a
                .iter()
                .copied()
                .filter(|x| {
                    left.iter()
                        .position(|y| y == x)
                        .map(|at| left.remove(at))
                        .is_some()
                })
                .collect();
            let mut out = Vec::new();
            if intersect_into(&a, &b, &mut out) {
                assert_eq!(out, expected, "{a:?} {b:?}");
                let mut place = a.clone();
                assert!(intersect_tail(&mut place, 0, &b));
                assert_eq!(place, expected, "{a:?} {b:?}");
            }
        }
    }
}
