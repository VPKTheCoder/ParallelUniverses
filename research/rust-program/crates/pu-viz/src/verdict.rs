//! Curation: which catalog entries are retired from the visual atlas, and
//! why.
//!
//! "Retired" does not mean "proven false". It means the entry has a
//! documented defect: it is incoherent (an undefined model or a category
//! error), non-observable (no measurement could report it), empirically
//! excluded, or a framework mismatch (the variant belongs to a different
//! family). Merely speculative or merely hard to test is *not* grounds for
//! retirement; those entries stay in the atlas.

use pu_core::theory::Theory;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Grounds {
    /// The variant is not a defined model, or the probe is a category error.
    Incoherent,
    /// Nothing measurable could report this probe.
    NonObservable,
    /// The specific model is excluded by data or by a known pathology.
    Excluded,
    /// The variant belongs to a different framework than its family.
    Mismatch,
}

impl Grounds {
    pub fn label(self) -> &'static str {
        match self {
            Self::Incoherent => "incoherent",
            Self::NonObservable => "non-observable",
            Self::Excluded => "excluded",
            Self::Mismatch => "framework mismatch",
        }
    }
}

/// One rule. `variant`/`probe` of `None` mean "all".
#[derive(Clone, Copy, Debug)]
pub struct Retirement {
    pub family: u8,
    pub variant: Option<u8>,
    pub probe: Option<u8>,
    pub grounds: Grounds,
    pub reason: &'static str,
}

impl Retirement {
    pub fn matches(&self, t: &Theory) -> bool {
        t.family == self.family
            && self.variant.is_none_or(|v| t.variant == v)
            && self.probe.is_none_or(|p| t.probe == p)
    }

    /// How many catalog entries this rule matches on its own.
    pub fn matches_count(&self) -> usize {
        pu_core::catalog::all_theories()
            .filter(|t| self.matches(t))
            .count()
    }
}

pub static RETIREMENTS: &[Retirement] = &[
    Retirement {
        family: 2,
        variant: Some(0),
        probe: None,
        grounds: Grounds::Excluded,
        reason: "the DGP self-accelerating branch carries a scalar ghost",
    },
    Retirement {
        family: 4,
        variant: Some(2),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "quantum suicide is a popular thought experiment, not a research line",
    },
    Retirement {
        family: 5,
        variant: Some(1),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "Bohmian trajectories in a brane gas are not a defined model",
    },
    Retirement {
        family: 5,
        variant: Some(4),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "Bohmian field theory in the bulk is not worked out",
    },
    Retirement {
        family: 5,
        variant: None,
        probe: Some(3),
        grounds: Grounds::NonObservable,
        reason: "instantaneous influence is unobservable by no-signalling",
    },
    Retirement {
        family: 6,
        variant: Some(6),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "collapse in the dark sector has no worked-out dynamics",
    },
    Retirement {
        family: 6,
        variant: Some(7),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "objective collapse at brane collisions has no defined model",
    },
    Retirement {
        family: 7,
        variant: Some(6),
        probe: None,
        grounds: Grounds::Mismatch,
        reason: "string gas cosmology is a different framework, not a landscape vacuum",
    },
    Retirement {
        family: 7,
        variant: Some(7),
        probe: None,
        grounds: Grounds::Mismatch,
        reason: "swampland constraints bound the landscape rather than populate it",
    },
    Retirement {
        family: 12,
        variant: Some(0),
        probe: None,
        grounds: Grounds::Excluded,
        reason: "an exact mirror sector is excluded by BBN and N_eff",
    },
    Retirement {
        family: 17,
        variant: Some(5),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "third quantization has no accepted Hilbert-space construction",
    },
    Retirement {
        family: 19,
        variant: Some(1),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "pointer states in a brane gas are not a defined model",
    },
    Retirement {
        family: 19,
        variant: Some(6),
        probe: None,
        grounds: Grounds::Incoherent,
        reason: "spectator decoherence in the bulk is not a defined model",
    },
    Retirement {
        family: 24,
        variant: None,
        probe: Some(2),
        grounds: Grounds::NonObservable,
        reason: "joint two-brane energy is bookkeeping, not an observable",
    },
    Retirement {
        family: 15,
        variant: None,
        probe: Some(4),
        grounds: Grounds::NonObservable,
        reason: "no observational channel for pre-Big-Bang black-hole remnants",
    },
];

/// First matching rule, if any.
pub fn retire(t: &Theory) -> Option<&'static Retirement> {
    RETIREMENTS.iter().find(|r| r.matches(t))
}

#[cfg(test)]
mod tests {
    use super::*;
    use pu_core::catalog::all_theories;

    #[test]
    fn every_rule_bites_and_the_union_is_partial() {
        for (i, rule) in RETIREMENTS.iter().enumerate() {
            assert!(rule.matches_count() > 0, "rule {i} matches nothing");
        }
        let retired: Vec<_> = all_theories().filter(|t| retire(t).is_some()).collect();
        assert!(!retired.is_empty());
        assert!(retired.len() < 1000, "everything was retired");
        // No duplicates in the retired set by construction (one theory each).
        let mut ids: Vec<u16> = retired.iter().map(|t| t.id).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), retired.len());
    }

    #[test]
    fn rules_are_specific_and_never_cover_a_whole_family() {
        for rule in RETIREMENTS {
            assert!(rule.variant.is_some() || rule.probe.is_some());
            assert!(rule.matches_count() < 40);
        }
    }
}
