//! The coordinator: bounded work queue -> worker pool -> bounded result
//! queue -> single collector.
//!
//! Invariants:
//! - at most `slots` tasks are admitted at once (`Slots`);
//! - both queues have fixed capacity `slots`;
//! - the collector owns the only top-K heap and the only result buffer;
//! - the result set is written sorted by theory id, so the sink bytes and the
//!   checksum are deterministic regardless of completion order, worker count,
//!   or slot count.

use std::io;
use std::path::PathBuf;
use std::sync::Arc;
use std::thread;
use std::time::{Duration, Instant};

use pu_core::catalog::theory_from_index;
use pu_core::score::{FNV_OFFSET, TheoryResult, fnv1a};
use pu_core::theory::{THEORY_COUNT, TheoryId};
use pu_core::topk::{Ranked, TopK};

use crate::queue::BoundedQueue;
use crate::sink::BinarySink;
use crate::slots::Slots;

/// Laptop-friendly default: investigate 100 of the 1000 catalog hypotheses.
pub const DEFAULT_AGENTS: usize = 100;
/// Admission limit for in-flight tasks.
pub const DEFAULT_SLOTS: usize = 32;
/// How many ranked results to keep in memory.
pub const DEFAULT_TOP_K: usize = 16;
/// Worker stack size. Rust's default is 2 MiB; this code needs no recursion.
pub const DEFAULT_STACK_KIB: usize = 256;
/// Keep the default CPU concurrency modest on a laptop.
pub const MAX_DEFAULT_WORKERS: usize = 4;
/// Hard ceiling on requested worker threads (each gets a stack).
pub const MAX_WORKERS_LIMIT: usize = 256;
/// Hard ceiling on a requested worker stack.
pub const MAX_STACK_KIB: usize = 64 * 1024;

pub fn default_workers() -> usize {
    thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(2)
        .clamp(1, MAX_DEFAULT_WORKERS)
}

/// What to coordinate and how. `task_ids` are catalog indices; the CLI
/// selects them, the coordinator only executes them.
#[derive(Clone, Debug)]
pub struct RunConfig {
    pub task_ids: Vec<TheoryId>,
    pub workers: usize,
    pub slots: usize,
    pub top_k: usize,
    pub stack_kib: usize,
    pub sink_path: Option<PathBuf>,
}

impl RunConfig {
    pub fn new(task_ids: Vec<TheoryId>) -> Self {
        Self {
            task_ids,
            workers: default_workers(),
            slots: DEFAULT_SLOTS,
            top_k: DEFAULT_TOP_K,
            stack_kib: DEFAULT_STACK_KIB,
            sink_path: None,
        }
    }

    /// Every catalog theory, one task each.
    pub fn full_catalog() -> Self {
        Self::new((0..THEORY_COUNT as TheoryId).collect())
    }

    pub fn tasks(&self) -> usize {
        self.task_ids.len()
    }

    pub fn validate(&self) -> io::Result<()> {
        let bad = |msg: String| Err(io::Error::new(io::ErrorKind::InvalidInput, msg));
        if self.workers == 0 {
            return bad("workers must be > 0".into());
        }
        if self.slots == 0 {
            return bad("slots must be > 0".into());
        }
        if self.stack_kib < 64 {
            return bad("stack-kib must be >= 64".into());
        }
        if self.workers > MAX_WORKERS_LIMIT {
            return bad(format!("workers must be <= {MAX_WORKERS_LIMIT}"));
        }
        if self.stack_kib > MAX_STACK_KIB {
            return bad(format!("stack-kib must be <= {MAX_STACK_KIB}"));
        }
        let mut seen = [false; THEORY_COUNT];
        for &id in &self.task_ids {
            if id as usize >= THEORY_COUNT {
                return bad(format!("task id {id} outside 0..{THEORY_COUNT}"));
            }
            if seen[id as usize] {
                return bad(format!("duplicate task id {id}"));
            }
            seen[id as usize] = true;
        }
        Ok(())
    }
}

/// Outcome of one coordinated run.
#[derive(Clone, Debug)]
pub struct RunReport {
    pub tasks: u64,
    pub completed: u64,
    pub peak_in_flight: u64,
    pub top: Vec<Ranked>,
    pub bytes_written: u64,
    pub checksum: u64,
    pub wall: Duration,
}

struct CollectorOutcome {
    top: Vec<Ranked>,
    completed: u64,
    checksum: u64,
    sink_bytes: u64,
}

/// Releases the admission slot a worker inherited from the submitter. On a
/// panic it also closes admission, so the submitter stops instead of waiting
/// forever for a result that will never arrive.
struct SlotGuard<'a> {
    slots: &'a Slots,
}

impl Drop for SlotGuard<'_> {
    fn drop(&mut self) {
        self.slots.release();
        if std::thread::panicking() {
            self.slots.close();
        }
    }
}

/// Closes the result queue and admission when the collector exits, normally
/// or by panic. Blocked workers then fail their push and stop.
struct CollectorGuard {
    results: Arc<BoundedQueue<TheoryResult>>,
    slots: Arc<Slots>,
}

impl Drop for CollectorGuard {
    fn drop(&mut self) {
        self.results.close();
        self.slots.close();
    }
}

/// Execute the configured tasks with bounded concurrency.
pub fn run(cfg: &RunConfig) -> io::Result<RunReport> {
    cfg.validate()?;
    let start = Instant::now();
    let task_count = cfg.task_ids.len();
    // Defensive clamps: capacities larger than the task count can never be
    // filled and would only cost memory.
    let slots_cap = cfg.slots.min(task_count.max(1));
    let top_k_cap = cfg.top_k.min(task_count);

    let work: Arc<BoundedQueue<TheoryId>> = Arc::new(BoundedQueue::new(slots_cap));
    let results: Arc<BoundedQueue<TheoryResult>> = Arc::new(BoundedQueue::new(slots_cap));
    let slots = Arc::new(Slots::new());

    let mut workers = Vec::with_capacity(cfg.workers);
    for i in 0..cfg.workers {
        let worker_work = Arc::clone(&work);
        let worker_results = Arc::clone(&results);
        let worker_slots = Arc::clone(&slots);
        let spawned = thread::Builder::new()
            .name(format!("pu-worker-{i}"))
            .stack_size(cfg.stack_kib * 1024)
            .spawn(move || {
                while let Some(id) = worker_work.pop() {
                    let _slot = SlotGuard {
                        slots: &worker_slots,
                    };
                    let theory = theory_from_index(id as usize);
                    if !worker_results.push(TheoryResult::of(&theory)) {
                        break;
                    }
                }
            });
        match spawned {
            Ok(handle) => workers.push(handle),
            Err(e) => {
                work.close();
                for handle in workers {
                    let _ = handle.join();
                }
                return Err(e);
            }
        }
    }

    let collector_slots = Arc::clone(&slots);
    let collector_results = Arc::clone(&results);
    let collector_top_k = top_k_cap;
    let collector_sink = cfg.sink_path.clone();
    let collector = thread::Builder::new()
        .name("pu-collector".into())
        .stack_size(cfg.stack_kib * 1024)
        .spawn(move || -> io::Result<CollectorOutcome> {
            let _guard = CollectorGuard {
                results: Arc::clone(&collector_results),
                slots: collector_slots,
            };
            let mut top = TopK::new(collector_top_k);
            let mut records: Vec<TheoryResult> = Vec::with_capacity(task_count);
            for _ in 0..task_count {
                let Some(result) = collector_results.pop() else {
                    break;
                };
                top.push(result.id, result.score);
                records.push(result);
            }
            records.sort_unstable_by_key(|r| r.id);
            let checksum = records
                .iter()
                .fold(FNV_OFFSET, |h, r| fnv1a(&r.to_bytes(), h));
            let sink_bytes = if let Some(path) = collector_sink.as_deref() {
                let mut sink = BinarySink::create(path)?;
                for result in &records {
                    sink.write(*result)?;
                }
                sink.finish()?.bytes
            } else {
                0
            };
            Ok(CollectorOutcome {
                top: top.into_sorted(),
                completed: records.len() as u64,
                checksum,
                sink_bytes,
            })
        });

    let collector = match collector {
        Ok(handle) => handle,
        Err(e) => {
            work.close();
            for handle in workers {
                let _ = handle.join();
            }
            return Err(e);
        }
    };

    // Admission control is the backpressure: a slot is taken before a task
    // is queued and released by the worker that finishes it.
    for &id in &cfg.task_ids {
        if !slots.acquire(slots_cap) {
            break;
        }
        if !work.push(id) {
            slots.release();
            break;
        }
    }
    work.close();

    let mut worker_failed = false;
    for handle in workers {
        if handle.join().is_err() {
            worker_failed = true;
        }
    }
    results.close();
    let outcome = collector
        .join()
        .map_err(|_| io::Error::other("collector panicked"))??;
    if worker_failed {
        return Err(io::Error::other("a worker panicked"));
    }

    Ok(RunReport {
        tasks: task_count as u64,
        completed: outcome.completed,
        peak_in_flight: slots.peak() as u64,
        top: outcome.top,
        bytes_written: outcome.sink_bytes,
        checksum: outcome.checksum,
        wall: start.elapsed(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cfg(task_ids: Vec<TheoryId>, workers: usize, slots: usize) -> RunConfig {
        RunConfig {
            task_ids,
            workers,
            slots,
            top_k: 16,
            stack_kib: 128,
            sink_path: None,
        }
    }

    #[test]
    fn coordinates_the_full_catalog() {
        let report = run(&cfg((0..1000).collect(), 4, 32)).unwrap();
        assert_eq!(report.tasks, 1000);
        assert_eq!(report.completed, 1000);
        assert!(
            report.peak_in_flight <= 32,
            "peak={}",
            report.peak_in_flight
        );
        assert_eq!(report.top.len(), 16);
        for pair in report.top.windows(2) {
            assert!(pair[0].score() >= pair[1].score());
            if pair[0].score() == pair[1].score() {
                assert!(pair[0].id < pair[1].id);
            }
        }
    }

    #[test]
    fn result_is_deterministic_across_concurrency() {
        let ids: Vec<TheoryId> = (0..1000).collect();
        let pa = std::env::temp_dir().join(format!("pu-det-a-{}.bin", std::process::id()));
        let pb = std::env::temp_dir().join(format!("pu-det-b-{}.bin", std::process::id()));
        let mut ca = cfg(ids.clone(), 1, 8);
        ca.sink_path = Some(pa.clone());
        let mut cb = cfg(ids, 4, 64);
        cb.sink_path = Some(pb.clone());
        let a = run(&ca).unwrap();
        let b = run(&cb).unwrap();
        assert_eq!(a.top, b.top);
        assert_eq!(a.checksum, b.checksum);
        assert_eq!(a.completed, b.completed);
        // Not just equal checksums: the actual sink bytes must match.
        assert_eq!(std::fs::read(&pa).unwrap(), std::fs::read(&pb).unwrap());
        std::fs::remove_file(pa).unwrap();
        std::fs::remove_file(pb).unwrap();
    }

    #[test]
    fn invalid_plans_are_rejected() {
        assert!(run(&cfg(vec![0, 0], 1, 4)).is_err());
        assert!(run(&cfg(vec![1000], 1, 4)).is_err());
        assert!(run(&cfg(vec![0], 0, 4)).is_err());
        assert!(run(&cfg(vec![0], 1, 0)).is_err());
        assert!(run(&cfg(vec![0], MAX_WORKERS_LIMIT + 1, 4)).is_err());
        let mut c = cfg(vec![0], 1, 4);
        c.stack_kib = MAX_STACK_KIB + 1;
        assert!(run(&c).is_err());
    }

    #[test]
    fn oversized_caps_are_clamped_to_the_task_count() {
        let mut c = cfg((0..10).collect(), 2, 1_000_000);
        c.top_k = 1_000_000;
        let report = run(&c).unwrap();
        assert_eq!(report.completed, 10);
        assert!(report.peak_in_flight <= 10);
        assert_eq!(report.top.len(), 10);
    }

    #[test]
    fn sink_bytes_are_sorted_and_complete() {
        let path = std::env::temp_dir().join(format!("pu-run-{}.bin", std::process::id()));
        let mut c = cfg((0..1000).collect(), 4, 32);
        c.sink_path = Some(path.clone());
        let report = run(&c).unwrap();
        assert_eq!(report.bytes_written, 1000 * 24);
        let mut ids = Vec::new();
        let stats = crate::sink::read_results(&path, |r| ids.push(r.id)).unwrap();
        assert_eq!(stats.records, 1000);
        assert_eq!(stats.checksum, report.checksum);
        assert_eq!(ids, (0..1000).collect::<Vec<u16>>());
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn partial_plans_work() {
        let ids: Vec<TheoryId> = vec![0, 17, 999];
        let report = run(&cfg(ids, 2, 1)).unwrap();
        assert_eq!(report.completed, 3);
        assert!(report.peak_in_flight <= 1);
    }

    #[test]
    fn slot_guard_closes_admission_on_panic() {
        let slots = Arc::new(Slots::new());
        assert!(slots.acquire(1));
        let worker_slots = Arc::clone(&slots);
        let handle = std::thread::spawn(move || {
            let _slot = SlotGuard {
                slots: &worker_slots,
            };
            panic!("intentional worker panic");
        });
        assert!(handle.join().is_err());
        assert_eq!(slots.active(), 0);
        assert!(slots.is_closed());
        assert!(!slots.acquire(1));
    }
}
