//! Measures the real peak heap of a 1000-task coordinated run with a
//! counting global allocator.
//!
//! Thread stacks are virtual memory requested from the OS, not the Rust
//! allocator, so this counter covers queues, buffers, top-K and bookkeeping.
//! The budget in `pu_core::memory` predicts roughly 40 KiB; the threshold
//! below is deliberately looser than the measurement so it catches
//! regressions without being flaky.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering};

struct Counting;

static CURRENT: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

// SAFETY: every method forwards to the system allocator and only adds
// bookkeeping; allocation layouts are passed through unchanged.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            let now = CURRENT.fetch_add(layout.size(), Ordering::SeqCst) + layout.size();
            PEAK.fetch_max(now, Ordering::SeqCst);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        CURRENT.fetch_sub(layout.size(), Ordering::SeqCst);
        unsafe { System.dealloc(ptr, layout) };
    }
}

#[global_allocator]
static ALLOC: Counting = Counting;

#[test]
fn thousand_task_run_stays_under_128_kib_of_heap() {
    let path = std::env::temp_dir().join(format!("pu-peak-{}.bin", std::process::id()));
    let mut cfg = pu_coord::RunConfig::full_catalog();
    cfg.workers = 4;
    cfg.slots = 32;
    cfg.top_k = 16;
    cfg.stack_kib = 128;
    cfg.sink_path = Some(path.clone());

    // Warm up thread and file machinery once; measure the second run.
    pu_coord::run(&cfg).unwrap();
    let baseline = CURRENT.load(Ordering::SeqCst);
    PEAK.store(baseline, Ordering::SeqCst);

    let report = pu_coord::run(&cfg).unwrap();
    assert_eq!(report.completed, 1000);
    assert!(
        report.peak_in_flight > 0 && report.peak_in_flight <= 32,
        "peak={}",
        report.peak_in_flight
    );

    let peak = PEAK.load(Ordering::SeqCst).saturating_sub(baseline);
    eprintln!("measured peak heap during a 1000-task run: {peak} bytes");
    assert!(peak < 128 * 1024, "peak heap {peak} bytes exceeds 128 KiB");

    std::fs::remove_file(path).unwrap();
}
