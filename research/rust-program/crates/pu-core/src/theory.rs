//! Compact, plain-data theory records.
//!
//! A theory is identified by its position in the catalog:
//! `id = family * 40 + variant * 5 + probe`. Nothing is stored as a `String`,
//! so 1000 theories occupy 20 KB if materialized, and zero heap bytes when
//! streamed from the catalog iterator.

/// Stable catalog index, 0..1000.
pub type TheoryId = u16;

pub const FAMILY_COUNT: usize = 25;
pub const VARIANT_COUNT: usize = 8;
pub const PROBE_COUNT: usize = 5;
pub const THEORY_COUNT: usize = FAMILY_COUNT * VARIANT_COUNT * PROBE_COUNT;
/// Hypotheses in one family (8 variants x 5 probes).
pub const THEORIES_PER_FAMILY: usize = VARIANT_COUNT * PROBE_COUNT;

/// One hypothesis: a (family, variant, probe) triple plus heuristic triage
/// weights. `#[repr(C)]` keeps the layout predictable; the size is asserted
/// in the tests.
#[derive(Clone, Copy, Debug, PartialEq)]
#[repr(C)]
pub struct Theory {
    pub id: TheoryId,
    pub family: u8,
    pub variant: u8,
    pub probe: u8,
    pub cost_tier: u8,
    pub prior: f32,
    pub testability: f32,
    pub info_gain: f32,
}

impl Theory {
    /// Linear catalog index of a triple.
    pub const fn index(family: u8, variant: u8, probe: u8) -> usize {
        family as usize * (VARIANT_COUNT * PROBE_COUNT)
            + variant as usize * PROBE_COUNT
            + probe as usize
    }

    /// Construct a record for a triple with explicit triage weights.
    pub const fn new(
        family: u8,
        variant: u8,
        probe: u8,
        prior: f32,
        testability: f32,
        info_gain: f32,
        cost_tier: u8,
    ) -> Self {
        Self {
            id: Self::index(family, variant, probe) as TheoryId,
            family,
            variant,
            probe,
            cost_tier,
            prior,
            testability,
            info_gain,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalog_arithmetic() {
        assert_eq!(THEORY_COUNT, 1000);
        assert_eq!(Theory::index(0, 0, 0), 0);
        assert_eq!(Theory::index(0, 0, 4), 4);
        assert_eq!(Theory::index(0, 1, 0), 5);
        assert_eq!(Theory::index(24, 7, 4), 999);
    }

    #[test]
    fn theory_record_is_20_bytes() {
        assert_eq!(core::mem::size_of::<Theory>(), 20);
    }
}
