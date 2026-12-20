#![forbid(unsafe_code)]
//! `pu-core`: the compact hypothesis space for the parallel-universe
//! research program.
//!
//! The catalog is generated from static tables rather than stored as 1000
//! heap-allocated strings. A [`Theory`] is 20 bytes of plain data; its
//! human-readable description is formatted on demand from `&'static str`
//! tables, so enumerating the whole catalog allocates nothing.
//!
//! The 1000 hypotheses are the triples
//! `family (25) x variant (8) x probe channel (5)`. Families are distinct
//! research frameworks (warped branes, DGP, eternal inflation, many-worlds,
//! ...); variants are model refinements inside a family; probe channels ask
//! what signature the variant would leave in gravitational, cosmological,
//! quantum, particle, or tabletop measurements.

pub mod catalog;
pub mod memory;
pub mod score;
pub mod theory;
pub mod topk;

pub use catalog::{FAMILIES, FamilySpec, PROBE_CHANNELS, all_theories, theory};
pub use score::{TheoryResult, Triage, score, triage};
pub use theory::{
    FAMILY_COUNT, PROBE_COUNT, THEORIES_PER_FAMILY, THEORY_COUNT, Theory, TheoryId, VARIANT_COUNT,
};
pub use topk::{Ranked, TopK};
