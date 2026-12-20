# Scheduler Review

Scope: `crates/pu-coord/src/queue.rs`, `slots.rs`, `scheduler.rs` (including
their unit tests) and `crates/pu-coord/tests/memory_peak.rs`.

Method: full read of the four files plus the code they depend on (`pu-core`
`topk.rs`, `score.rs`, `catalog.rs`, `sink.rs`), reasoned interleavings, and
`cargo test -p pu-coord` (12 unit + 1 integration test pass) with the
`memory_peak` test repeated 20 times. Nothing was modified.

## Findings

### 1. Major - lost wakeup in `BoundedQueue`: `closed` is checked outside the mutex

`crates/pu-coord/src/queue.rs:61-62, 79-83, 97-101`

`close()` stores the `closed` atomic without taking the mutex that guards
`State`, while `push`/`pop` evaluate `!closed` as part of their wait predicate
and then call `Condvar::wait`. Concrete interleaving for a consumer:

1. `pop` locks the state, sees `len == 0`, loads `closed == false` (line 79).
2. Another thread runs `close()` (line 98) and `notify_all` (lines 99-100)
   while nobody is waiting yet.
3. `pop` calls `not_empty.wait(state)` (line 82) and parks with no future
   notify coming.

In the scheduler this is permanent: `work.close()` happens after the last
push (`scheduler.rs:218`) and `results.close()` after every worker has joined
(`scheduler.rs:226`), so nothing can ever notify the parked worker or
collector again - `run` hangs in the join loop. `Acquire`/`Release` ordering
does not help here; this is a check-then-wait atomicity race, not a visibility
problem. The same interleaving exists for `push` waiting on `not_full`
(line 62), and `Drop` (line 108) closes the queue the same way.

Fix: move `closed` into `State` as a plain `bool` and set it while holding the
mutex in `close()` (notify after unlocking is fine once the predicate is
mutex-guarded). A `wait_timeout` re-check would also close the hole but the
mutex-guarded flag is the standard, cheap fix.

### 2. Major - a worker panic can hang `run` forever instead of returning an error

`crates/pu-coord/src/scheduler.rs:140-146, 170, 212, 220-225`
(documented behavior at `docs/COORDINATION.md:57-59`)

The slot acquired at line 212 is released only by the collector (line 175)
or by main on a failed `work.push` (line 214). If a worker panics after
popping a task, that task's slot is never released. Concrete case:
`workers = 1, slots = 1, 1000 tasks`. Main is normally blocked in
`slots.acquire(1)`; the worker panics; the collector is blocked in
`results.pop()`; nothing ever wakes main. The hang is permanent and the
`worker_failed` handling at lines 220-232 is never reached. With several
workers the same happens once all workers have died while main is blocked.
The `break` at line 143 on a failed result push also leaks the slot - it is
unreachable today only because `results.close()` happens after the joins.

Fix: tie a slot to the task with an RAII guard that releases on drop unless
disarmed after a successful result push; give `Slots` a closed/aborted state
so `acquire` can return an error; and close `results` from a drop guard in
the worker so the collector can never wait for results from a dead worker.

### 3. Minor - a collector panic deadlocks the workers and the producer

`crates/pu-coord/src/scheduler.rs:166-196, 221-226`

The collector is the only consumer of `results`, and `results.close()`
(line 226) runs only after all workers are joined. If the collector panics
before draining, workers fill the results queue (capacity `slots`) and block
in `results.push` (line 142); main blocks joining them (lines 221-225) and
never reaches `collector.join()` (line 227). With `tasks > slots` the hang is
guaranteed. Today the collector has no obvious panic site (`TopK::push`
handles `cap == 0`, sink errors are returned with `?` after the drain loop),
so this is a robustness gap rather than a live bug.

Fix: an RAII guard inside the collector closure that closes `results` on
drop, and/or don't block indefinitely joining workers before the collector;
surface a collector panic as an error.

### 4. Minor - `push` can enqueue after `close()` has returned

`crates/pu-coord/src/queue.rs:59-73`

`closed` is checked at line 64 while holding the mutex, but `close()` does not
take that mutex, so a push that passed the check can still insert and return
`true` after `close()` returned. The queue drains after close, so nothing is
lost, but the documented "no further pushes are accepted" is violated. Same
root cause as #1; the mutex-guarded flag fixes both.

### 5. Minor - `Slots::release` underflows in release builds if ever unbalanced, and `acquire` cannot fail

`crates/pu-coord/src/slots.rs:24-40` (`debug_assert` at line 36, subtraction
at line 37)

Only a `debug_assert` protects the decrement. In a release build a double
release wraps `active` to `usize::MAX` and every later `acquire` blocks
forever; conversely, a leaked slot (see #2) makes `acquire` block with no way
out. The cap is also passed per `acquire` call instead of being stored, so the
admission invariant depends entirely on every caller passing the same value.

Fix: use `checked_sub`/`saturating_sub`, introduce a `SlotGuard` that releases
on drop, and store the capacity plus a closed/aborted state so `acquire` can
fail instead of hanging.

### 6. Minor - `memory_peak` asserts an invariant the scheduler does not guarantee

`crates/pu-coord/tests/memory_peak.rs:56`

`assert_eq!(report.peak_in_flight, 32)` assumes main always gets all 32 slots
outstanding before the collector releases any. That is overwhelmingly likely
but not guaranteed: `peak` is a max over actual concurrent holdings and
nothing in `run` forces 32 simultaneous slots - a fast collector (or main
being preempted) can keep the observed peak below 32. The test repeated 20
times without failing, but it is a probabilistic assertion.

Fix: assert the real invariant `peak <= 32` (and `peak >= 1` for a non-empty
plan), or force the window to fill deterministically (e.g., a collector that
pauses) if the intent is to prove 32 admissions are possible.

### 7. Minor - the determinism claim is broader than the test that enforces it

`crates/pu-coord/src/scheduler.rs:8-10, 279-287`; `docs/COORDINATION.md:40-53`

For a successful run the code does enforce determinism: the collector sorts
by unique theory id before checksumming and writing (`scheduler.rs:177-189`),
and `TopK` compares `Ranked` by a total order with lower-id tie-break
(`topk.rs:33-46`), so `top` is independent of arrival order. The test,
however, only compares `top`, `checksum` and `completed` for
`(workers, slots) = (1, 8)` vs `(4, 64)`: it never compares sink bytes across
configurations, never varies `top_k`, never repeats runs (one lucky ordering
could hide an order-dependent bug), and never checks a partial plan against a
reference. `peak_in_flight` and `wall` are nondeterministic fields of the same
report but are not claimed deterministic.

Fix: run several `(workers, slots, top_k)` combinations, write sinks, and
compare bytes + checksum against a single-worker reference; assert
`completed == tasks` for every successful run.

### 8. Minor - unbounded configuration values: stack multiplication overflow and large allocations

`crates/pu-coord/src/scheduler.rs:78-100 (validate), 128-129, 133, 138, 165`

`validate` lower-bounds `stack_kib` but does not upper-bound it, so
`cfg.stack_kib * 1024` can overflow `usize` (panic in debug, wrap in release).
`slots` is unbounded and directly sizes both queue allocations, and `workers`
is unbounded despite being real OS threads. The CLI happens to clamp `slots`
to the task count (`crates/pu-cli/src/main.rs:276`) but the library does not.

Fix: validate upper bounds (stack, slots, workers, top_k) and use
`checked_mul` for the stack size.

### 9. Nit - a worker failure can be masked by a collector error

`crates/pu-coord/src/scheduler.rs:227-232`

`collector.join()??` runs before the `worker_failed` check, so if both the
collector and a worker failed, the worker panic is never reported. Check
`worker_failed` first, or return an error that mentions both.

## Checked and found sound

- `Slots` has no lost wakeup: `active` is mutated under the mutex in both
  `acquire` and `release`, and the waiter re-checks the predicate under the
  lock after every notify (`slots.rs:26-39`).
- The normal (panic-free) pipeline cannot deadlock: the collector always
  drains `results` and releases one slot per result, so every held slot is
  eventually released even when both queues are full (`scheduler.rs:169-176`).
- Mutex poisoning is handled consistently with `unwrap_or_else(|e|
  e.into_inner())` in both primitives, so a panic inside a lock does not
  cascade into a poisoned-lock panic.
- `TopK` keeps the K best under a total order, so the bounded heap is
  insertion-order independent (`topk.rs:62-94`).
- `RunConfig::validate` rejects duplicates, out-of-range ids, and zero
  workers/slots before any thread starts (`scheduler.rs:78-100`).

## Verdict

The happy path is sound: I found no normal-operation deadlock, no slot leak,
and no source of nondeterminism in a successful run - the determinism claim is
enforced by construction (sort by unique id before checksum/sink, plus an
order-independent TopK), though the test only samples two configurations. The
one real correctness defect in normal operation is the `BoundedQueue` lost
wakeup (#1), a rare but permanent hang caused by checking `closed` outside the
mutex; the failure paths around worker/collector panics (#2, #3) can also hang
instead of returning an error, contradicting `COORDINATION.md`. The remaining
items are test-robustness and API-hardening gaps, not wrong results. I would
fix #1 and #2 before relying on this coordinator for long runs.

## Remediation after this review

- **#1 fixed**: `closed` now lives in the mutex-guarded `State` of
  `BoundedQueue`; `close()` sets it under the lock before notifying.
- **#2 fixed**: workers hold a `SlotGuard` that releases on drop (including
  unwind) and closes admission on panic; `Slots::acquire` returns `bool`, and
  a `CollectorGuard` closes results and admission when the collector exits.
  `slot_guard_closes_admission_on_panic` covers the panic path directly.
- **#3 fixed** by the same `CollectorGuard`.
- **#4 fixed** by the mutex-guarded `closed` flag.
- **#5 addressed**: `release` saturates, `acquire` can fail, and the guard
  makes release RAII.
- **#6 fixed**: the memory test now asserts `0 < peak <= 32`.
- **#7 improved**: the determinism test writes sinks for both configurations
  and compares raw bytes, not just checksums. It still does not sweep every
  `(workers, slots, top_k)` combination.
- **#8 fixed**: `workers <= 256`, `stack_kib <= 65536`, and slots/top-K are
  clamped to the task count in `run` and in `memory::budget`.
- **#9 remains open**: a worker error can still be masked by a collector
  error; the run returns an error either way.
