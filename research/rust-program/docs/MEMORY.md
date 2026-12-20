# Memory Design

Target: coordinate 1000 research tasks in tens of kilobytes, not tens of
megabytes, without `unsafe`.

## Record sizes

| Record | Bytes | Fields |
|---|---:|---|
| `Theory` | 20 | `u16` id, four `u8` tags, three `f32` weights |
| `TheoryResult` | 24 | `u16` id, seven `u8` fields, four `f32` values |
| `Ranked` | 8 | `u32` score bits, `u16` id |
| Task id | 2 | `u16` catalog index |

These are asserted with `size_of` in the test suite, so a layout regression
fails the build.

## Why the catalog is cheap

`FAMILIES` is a static table of `&'static str` slices in read-only data.
A `Theory` is plain data; its description is formatted on demand into the
caller's formatter. Enumerating all 1000 theories allocates nothing. If the
records were materialized they would be 20,000 bytes; a run streams them from
ids instead and never allocates that array.

## Budget for `tasks=1000 workers=4 slots=32 top_k=16 stack=256 KiB sink=8 KiB`

| Item | Bytes |
|---|---:|
| Work queue (32 x 2) | 64 |
| Result queue (32 x 24) | 768 |
| Top-K heap (16 x 8) | 128 |
| Result buffer (1000 x 24) | 24,000 |
| Sink buffer | 8,192 |
| **Heap total** | **33,152** |
| Worker stacks (4 x 256 KiB, virtual) | 1,048,576 |
| Resident total | 1,081,728 |

`pu memory --agents 1000` prints this table.

## Measured

`crates/pu-coord/tests/memory_peak.rs` installs a counting global allocator,
warms up the thread/file machinery, resets the peak, and runs 1000 tasks with
a sink:

```text
measured peak heap during a 1000-task run: 33607 bytes
```

That is 32.8 KiB, against a 128 KiB regression threshold. The 455-byte gap
from the analytic budget is allocator bookkeeping and thread runtime
metadata, not catalog data.

## Techniques

1. **No per-theory strings**: static string tables, formatted on demand.
2. **Small ids**: `u16` indexes instead of pointers or UUIDs.
3. **Plain records**: `Copy` structs moved through queues; no boxing.
4. **Fixed-capacity ring buffers**: one allocation per queue, never grows.
5. **Bounded admission**: `Slots` caps in-flight tasks independently of the
   queues.
6. **Top-K, not full sort**: `K * 8` bytes to rank any number of results.
7. **Streaming report reader**: 8 KiB `BufReader` plus a 24-byte stack buffer;
   constant memory for arbitrarily long result files.
8. **Small thread stacks**: 256 KiB default instead of Rust's 2 MiB, since the
   code has no deep recursion.
9. **Zero dependencies**: no transitive runtime or allocator surprises.
10. **Release profile**: `opt-level = "s"`, LTO, one codegen unit, stripped.
11. **Capacity clamps**: slots and top-K never exceed the task count, and
    workers/stacks have hard ceilings, so a mistyped CLI value cannot become a
    huge allocation.

## Known non-hot-path allocations

`pu verify` and `pu catalog` build display strings; `pu verify` also holds a
`HashSet` of 1000 descriptions. Argument parsing keeps the argv vector.
These are verification/UI paths, not the coordinated run, and are not counted
in the budget. The library crates forbid `unsafe_code`, so the bounded queue
is implemented with a pre-filled `Vec` rather than uninitialized memory.
