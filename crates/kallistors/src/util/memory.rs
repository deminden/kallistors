//! Memory for the large tables that read mapping looks up at random.

/// Types that any bytes of the right length are a value of.
///
/// # Safety
/// No padding and no invalid bit patterns.
pub(crate) unsafe trait Plain {}
// SAFETY: integers, one of them behind a `Cell`-like wrapper.
unsafe impl Plain for u16 {}
unsafe impl Plain for u32 {}
unsafe impl Plain for u64 {}
unsafe impl Plain for [u16; 2] {}
unsafe impl Plain for std::sync::atomic::AtomicU16 {}

/// Zeros whose pages are first touched by whoever writes to them.
pub(crate) fn zeroed<T: Plain>(len: usize) -> Vec<T> {
    let layout = std::alloc::Layout::array::<T>(len).expect("table size");
    if layout.size() == 0 {
        return Vec::new();
    }
    // SAFETY: the layout is not empty and is the one `Vec<T>` frees with, and
    // zeros are valid values of a `Plain` type.
    let values = unsafe {
        let data = std::alloc::alloc_zeroed(layout);
        if data.is_null() {
            std::alloc::handle_alloc_error(layout);
        }
        Vec::from_raw_parts(data.cast(), len, len)
    };
    prefer_large_pages(values.as_ptr(), len);
    values
}

/// Ask for 2 MiB pages behind an allocation that has not been touched yet.
/// Random lookups in ordinary pages also miss the address translation cache.
pub(crate) fn prefer_large_pages<T>(start: *const T, len: usize) {
    #[cfg(target_os = "linux")]
    {
        const LARGE: usize = 2 << 20;
        let (start, bytes) = (start as usize, len * std::mem::size_of::<T>());
        let (first, end) = (
            start.next_multiple_of(LARGE),
            (start + bytes) / LARGE * LARGE,
        );
        if first < end {
            // SAFETY: whole pages inside the caller's allocation. This is a
            // hint: contents and addresses stay, and failure changes nothing.
            unsafe { libc::madvise(first as *mut _, end - first, libc::MADV_HUGEPAGE) };
        }
    }
    #[cfg(not(target_os = "linux"))]
    let _ = (start, len);
}
