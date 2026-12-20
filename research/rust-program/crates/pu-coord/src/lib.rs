#![forbid(unsafe_code)]
//! `pu-coord`: bounded-concurrency coordination for the research program.
//!
//! The unit of parallelism is a **logical research task**, not an OS thread
//! and not an LLM call. `--agents 100` means 100 tasks in flight at the
//! coordinator's admission limit; the actual CPU concurrency is `--workers`.
//! Everything is bounded: work queue, result queue, in-flight slots, top-K,
//! and the deterministic result buffer. See `docs/COORDINATION.md`.

pub mod queue;
pub mod scheduler;
pub mod sink;
pub mod slots;

pub use queue::BoundedQueue;
pub use scheduler::{RunConfig, RunReport, default_workers, run};
pub use sink::{BinarySink, SinkStats, read_results};
