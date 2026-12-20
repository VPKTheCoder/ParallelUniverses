# Memory Audit (independent subagent review)

A subagent audited the workspace for heap allocations and boundedness on
2026-12-17. This is a summary of its report; the code is the authority.

## Verdict

No unbounded or growing container, no leak, and no per-task allocation was
found in the coordinated run. The worker and collector loops allocate zero
bytes per task: the catalog streams from static tables, results move through
pre-filled ring buffers, and `TopK` never grows past K.

## Allocations, by role

| Site | Bound |
|---|---|
| Two ring buffers (`slots` records each) | `slots x 2 B` + `slots x 24 B` |
| Top-K heap | `K x 8 B` |
| Collector result buffer | `tasks x 24 B` (24 KB at 1000) |
| Sink / reader buffers | 8 KiB each |
| Worker threads and names | `workers` (capped at 256) |
| `select_ids` heap | `agents x 8 B`, clamped to catalog size |
| `pu verify` description set | 1000 owned strings, cold path |

## Residual risks and their disposition

1. **Oversized CLI capacities** could have forced huge allocations
   (`--agents 1e9` -> 8 GB heap) even though the catalog has 1000 entries.
   Fixed: slots and top-K clamp to the task count, `select_ids` clamps to the
   family/catalog size, and workers/stacks have hard ceilings. New tests cover
   the clamp.
2. **The collector buffer scales with task count** (24 B per task) because the
   output is sorted for determinism. It is capped at 24 KB by the catalog's
   1000 unique ids; a streaming mode for larger inputs would need an external
   sort, which is not worth it at this scale.
3. **`pu verify` transient** (two `HashSet`s plus 1000 description strings,
   roughly 100-150 KB) is the largest transient in the CLI. It is a cold
   verification path, not part of a coordinated run.

## Measured

Counting global allocator, 1000 tasks, 4 workers, 32 slots, top-K 16, sink:
**33,607 bytes peak heap**. The analytic budget is 33,152 bytes; the gap is
allocator and thread bookkeeping. Worker stacks are virtual address space,
not heap.
