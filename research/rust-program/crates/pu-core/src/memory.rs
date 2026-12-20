//! A transparent byte budget for one coordinated run.
//!
//! Everything counted here is either heap or per-thread stack. Static catalog
//! tables live in read-only data and are not duplicated per run. The numbers
//! are `size_of` arithmetic, not measurements; the allocator test in
//! `pu-coord/tests/memory_peak.rs` measures the actual peak heap.

use std::mem::size_of;

use crate::score::TheoryResult;
use crate::theory::{THEORY_COUNT, Theory};
use crate::topk::Ranked;

#[derive(Clone, Copy, Debug, Default)]
pub struct MemoryBudget {
    /// One `Theory` record (20 B), if the catalog is materialized.
    pub theory_record: usize,
    /// Full catalog materialized (`THEORY_COUNT * theory_record`).
    pub catalog_materialized: usize,
    /// One work-queue slot (`u16` theory id).
    pub task_record: usize,
    /// One result record (24 B).
    pub result_record: usize,
    /// One top-K entry (8 B).
    pub ranked_record: usize,
    /// Work queue: `slots * task_record`.
    pub work_queue: usize,
    /// Result queue: `slots * result_record`.
    pub result_queue: usize,
    /// Top-K heap: `top_k * ranked_record`.
    pub topk: usize,
    /// Collector's deterministic result buffer: `tasks * result_record`.
    pub result_buffer: usize,
    /// Sink write buffer.
    pub sink_buffer: usize,
    /// Sum of the heap-resident buffers above.
    pub heap_total: usize,
    /// Worker stacks: `workers * stack_kib * 1024` (virtual, not heap).
    pub worker_stacks: usize,
    /// Heap plus stacks.
    pub resident_total: usize,
}

/// Budget for `tasks` coordinated investigations with `workers` OS threads,
/// at most `slots` in-flight tasks, a top-K of `top_k`, `stack_kib` per
/// worker, and a `sink_buffer`-byte output buffer.
pub fn budget(
    tasks: usize,
    workers: usize,
    slots: usize,
    top_k: usize,
    stack_kib: usize,
    sink_buffer: usize,
) -> MemoryBudget {
    // A run never has more tasks in flight than tasks, and never ranks more
    // results than tasks. Clamp so oversized CLI values cannot turn into
    // oversized allocations.
    let slots = slots.min(tasks.max(1));
    let top_k = top_k.min(tasks);
    let theory_record = size_of::<Theory>();
    let task_record = size_of::<u16>();
    let result_record = size_of::<TheoryResult>();
    let ranked_record = size_of::<Ranked>();

    let work_queue = slots * task_record;
    let result_queue = slots * result_record;
    let topk = top_k * ranked_record;
    let result_buffer = tasks * result_record;
    let heap_total = work_queue + result_queue + topk + result_buffer + sink_buffer;
    let worker_stacks = workers * stack_kib * 1024;

    MemoryBudget {
        theory_record,
        catalog_materialized: THEORY_COUNT * theory_record,
        task_record,
        result_record,
        ranked_record,
        work_queue,
        result_queue,
        topk,
        result_buffer,
        sink_buffer,
        heap_total,
        worker_stacks,
        resident_total: heap_total + worker_stacks,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_stay_under_64_kib_of_heap() {
        let b = budget(1000, 8, 64, 16, 256, 8 * 1024);
        assert_eq!(b.result_record, 24);
        assert_eq!(b.task_record, 2);
        assert_eq!(b.ranked_record, 8);
        assert!(b.heap_total < 64 * 1024, "heap_total={}", b.heap_total);
        assert_eq!(b.catalog_materialized, 20_000);
    }

    #[test]
    fn oversized_capacities_are_clamped() {
        let huge = budget(100, 4, 1_000_000, 1_000_000, 256, 8 * 1024);
        let sane = budget(100, 4, 100, 100, 256, 8 * 1024);
        assert_eq!(huge.heap_total, sane.heap_total);
        assert_eq!(huge.work_queue, sane.work_queue);
        assert_eq!(huge.topk, sane.topk);
    }

    #[test]
    fn budget_scales_only_with_bounded_terms() {
        let a = budget(1000, 4, 64, 16, 256, 8 * 1024);
        let b = budget(1000, 8, 64, 16, 256, 8 * 1024);
        assert_eq!(a.heap_total, b.heap_total);
        assert!(b.worker_stacks > a.worker_stacks);
    }
}
