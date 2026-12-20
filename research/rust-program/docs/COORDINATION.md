# Coordination Design

## The honest scale statement

The request was "spawn 1000 subagents". This environment runs a handful of
real subagents concurrently, so the program separates two ideas:

- **Logical agents**: research tasks, up to 1000 (the whole catalog). They are
  cheap, bounded records, not LLM calls.
- **Workers**: real OS threads, defaulting to `min(cores, 4)` on a laptop.

`--agents 100` (the default) means 100 logical tasks pass through the
pipeline; `--workers` sets actual CPU concurrency; `--slots` caps how many
tasks may be in flight at once. Three real subagents were launched separately
for independent review of this workspace.

## Pipeline

```text
main thread          worker threads (W)              collector (1)
-----------          ------------------              -------------
Slots::acquire
work.push(id)  --->  work.pop()
                     TheoryResult::of
                     results.push(r)  ----------->   results.pop()
                                                     TopK.push
                                                     records.push
                                                     Slots::release
```

- `BoundedQueue<T>` is a fixed-capacity ring buffer (`Vec<T>` pre-filled,
  head/length indices) behind one mutex and two condition variables. Push
  blocks when full; pop blocks when empty; `close()` wakes everyone and turns
  the queue into a drain. No per-message allocation, no `unsafe`.
- `Slots` is admission control: a slot is taken before a task is queued and
  released by the worker that finishes it, through an RAII guard that also
  fires on panic. This is the backpressure that keeps both queues from being
  the only bound. `acquire` returns `false` once admission is closed, so the
  submitter cannot hang after a worker or collector failure.
- Both queues have capacity `slots`, so the pipeline is bounded end to end.

## Determinism

Workers finish in nondeterministic order, but the collector:

1. keeps only the top-K heap (`K * 8` bytes) plus a `Vec` of all results
   (24 bytes each; 24 KB for 1000 tasks),
2. sorts the result buffer by theory id,
3. folds an FNV-1a checksum over the sorted records,
4. writes the sink in that sorted order.

So worker count, slot count, and scheduling order do not change the output
bytes or the checksum. `result_is_deterministic_across_concurrency` runs the
same 1000 tasks with `(workers, slots) = (1, 8)` and `(4, 64)` and asserts
identical top-K and checksum.

## Failure behavior

- If a worker panics, its slot guard releases the admission slot and closes
  admission; the collector guard closes the result queue; `run` returns an
  error instead of hanging. `slot_guard_closes_admission_on_panic` tests this.
- If the collector exits (normally or by panic), its guard closes the result
  queue and admission, unblocking workers and the submitter.
- If thread spawn fails, already-spawned workers are closed and joined.
- `RunConfig::validate` rejects out-of-range or duplicate task ids, zero
  workers/slots, oversized worker/stack requests, and tiny stacks before any
  thread starts. Slots and top-K are clamped to the task count.

## Tests

| Test | What it pins |
|---|---|
| `queue::fifo_roundtrip` | FIFO order |
| `queue::push_blocks_until_space` | real backpressure |
| `queue::close_drains_then_ends` | close semantics |
| `queue::many_producers_lose_nothing` | 4 producers, 1000 items |
| `slots::never_exceeds_capacity` | admission cap under contention |
| `scheduler::coordinates_the_full_catalog` | all 1000 complete, peak <= slots |
| `scheduler::result_is_deterministic_across_concurrency` | output determinism |
| `scheduler::sink_bytes_are_sorted_and_complete` | 24-byte records, sorted, checksum |
| `scheduler::partial_plans_work` | single-slot pipeline |
| `scheduler::invalid_plans_are_rejected` | validation |
| `scheduler::slot_guard_closes_admission_on_panic` | panic releases the slot and closes admission |
| `memory_peak::thousand_task_run_stays_under_128_kib_of_heap` | measured heap |
