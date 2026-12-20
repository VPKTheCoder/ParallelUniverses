//! Deterministic triage scoring and the fixed-width result record.
//!
//! The score is a **heuristic prioritization aid**, not evidence:
//!
//! ```text
//! score = prior * testability * (1 + info_gain) / cost_tier
//! ```
//!
//! `prior` is the author's subjective plausibility for the family, decayed
//! slightly for later (more speculative) variants. `testability` and
//! `cost_tier` depend only on the probe channel. No number here is measured.

use crate::theory::Theory;

/// Policy thresholds for the triage buckets. They are a display convention,
/// not a scientific claim; change them and the ranking order is unchanged.
pub const PRIORITY_MIN: f32 = 0.40;
pub const PROMISING_MIN: f32 = 0.25;
pub const WATCH_MIN: f32 = 0.12;

/// Fixed-width on-disk record: 24 bytes, little-endian fields.
pub const RECORD_LEN: usize = 24;

pub const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
pub const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

/// FNV-1a, continued from an existing hash.
pub fn fnv1a(bytes: &[u8], mut hash: u64) -> u64 {
    for &b in bytes {
        hash ^= b as u64;
        hash = hash.wrapping_mul(FNV_PRIME);
    }
    hash
}

/// Triage bucket. Encoded as one byte in the result record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Triage {
    Priority = 0,
    Promising = 1,
    Watch = 2,
    Park = 3,
}

impl Triage {
    pub const fn from_code(code: u8) -> Self {
        match code {
            0 => Self::Priority,
            1 => Self::Promising,
            2 => Self::Watch,
            _ => Self::Park,
        }
    }

    pub const fn code(self) -> u8 {
        self as u8
    }

    pub const fn short(self) -> &'static str {
        match self {
            Self::Priority => "A",
            Self::Promising => "B",
            Self::Watch => "C",
            Self::Park => "D",
        }
    }

    pub const fn label(self) -> &'static str {
        match self {
            Self::Priority => "priority",
            Self::Promising => "promising",
            Self::Watch => "watch",
            Self::Park => "park",
        }
    }
}

/// Heuristic triage score in `[0, 1]`.
pub fn score(t: &Theory) -> f32 {
    let raw = t.prior * t.testability * (1.0 + t.info_gain) / t.cost_tier as f32;
    raw.clamp(0.0, 1.0)
}

pub fn triage(score: f32) -> Triage {
    if score >= PRIORITY_MIN {
        Triage::Priority
    } else if score >= PROMISING_MIN {
        Triage::Promising
    } else if score >= WATCH_MIN {
        Triage::Watch
    } else {
        Triage::Park
    }
}

/// The 24-byte record produced per investigated theory. Kept plain and
/// `Copy` so the scheduler can move it through fixed-capacity queues without
/// allocating.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[repr(C)]
pub struct TheoryResult {
    pub id: u16,
    pub family: u8,
    pub variant: u8,
    pub probe: u8,
    pub triage: u8,
    pub cost_tier: u8,
    pub reserved: u8,
    pub score: f32,
    pub prior: f32,
    pub testability: f32,
    pub info_gain: f32,
}

impl TheoryResult {
    pub fn of(t: &Theory) -> Self {
        let s = score(t);
        Self {
            id: t.id,
            family: t.family,
            variant: t.variant,
            probe: t.probe,
            triage: triage(s).code(),
            cost_tier: t.cost_tier,
            reserved: 0,
            score: s,
            prior: t.prior,
            testability: t.testability,
            info_gain: t.info_gain,
        }
    }

    pub fn triage(&self) -> Triage {
        Triage::from_code(self.triage)
    }

    /// Portable little-endian encoding, no `unsafe` transmute.
    pub fn to_bytes(self) -> [u8; RECORD_LEN] {
        let mut out = [0u8; RECORD_LEN];
        out[0..2].copy_from_slice(&self.id.to_le_bytes());
        out[2] = self.family;
        out[3] = self.variant;
        out[4] = self.probe;
        out[5] = self.triage;
        out[6] = self.cost_tier;
        out[7] = self.reserved;
        out[8..12].copy_from_slice(&self.score.to_le_bytes());
        out[12..16].copy_from_slice(&self.prior.to_le_bytes());
        out[16..20].copy_from_slice(&self.testability.to_le_bytes());
        out[20..24].copy_from_slice(&self.info_gain.to_le_bytes());
        out
    }

    pub fn from_bytes(bytes: &[u8; RECORD_LEN]) -> Self {
        let mut b2 = [0u8; 2];
        b2.copy_from_slice(&bytes[0..2]);
        let mut b4 = [0u8; 4];
        let mut f32_at = |range: core::ops::Range<usize>| {
            b4.copy_from_slice(&bytes[range]);
            f32::from_le_bytes(b4)
        };
        Self {
            id: u16::from_le_bytes(b2),
            family: bytes[2],
            variant: bytes[3],
            probe: bytes[4],
            triage: bytes[5],
            cost_tier: bytes[6],
            reserved: bytes[7],
            score: f32_at(8..12),
            prior: f32_at(12..16),
            testability: f32_at(16..20),
            info_gain: f32_at(20..24),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::catalog;

    #[test]
    fn result_record_is_24_bytes() {
        assert_eq!(core::mem::size_of::<TheoryResult>(), RECORD_LEN);
    }

    #[test]
    fn result_roundtrip() {
        for t in catalog::all_theories().take(50) {
            let r = TheoryResult::of(&t);
            assert_eq!(TheoryResult::from_bytes(&r.to_bytes()), r);
        }
    }

    #[test]
    fn record_bytes_roundtrip_for_arbitrary_patterns() {
        let mut state = 0x1234_5678_9abc_def0u64;
        for _ in 0..2000 {
            let mut bytes = [0u8; RECORD_LEN];
            for b in &mut bytes {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                *b = (state >> 33) as u8;
            }
            let r = TheoryResult::from_bytes(&bytes);
            assert_eq!(r.to_bytes(), bytes);
        }
    }

    #[test]
    fn score_is_bounded_and_monotone_in_prior() {
        let a = &catalog::FAMILIES[0];
        let mut lo = Theory::new(0, 0, 0, a.prior * 0.5, 0.7, 0.5, 2);
        let hi = Theory::new(0, 0, 0, a.prior, 0.7, 0.5, 2);
        let s_lo = score(&lo);
        let s_hi = score(&hi);
        assert!((0.0..=1.0).contains(&s_lo));
        assert!((0.0..=1.0).contains(&s_hi));
        assert!(s_hi > s_lo);
        // Cheap probe with identical weights scores higher.
        lo.cost_tier = 1;
        assert!(score(&lo) > s_lo);
    }

    #[test]
    fn triage_thresholds_are_total() {
        for s in [0.0f32, 0.11, 0.12, 0.24, 0.25, 0.39, 0.40, 1.0] {
            let t = triage(s);
            assert_eq!(Triage::from_code(t.code()), t);
        }
    }
}
