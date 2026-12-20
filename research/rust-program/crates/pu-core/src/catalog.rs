//! The 1000-hypothesis catalog, generated from static tables.
//!
//! `1000 = 25 families x 8 variants x 5 probe channels`. A family is a
//! research framework; a variant is a model refinement inside it; a probe
//! channel asks what signature the variant would leave in gravitational,
//! cosmological, quantum, particle, or tabletop measurements.
//!
//! The family priors are **subjective plausibility weights**, and the
//! testability/cost factors are heuristics keyed only on the probe channel.
//! They order a work queue; they are not evidence.

use core::fmt;

use crate::theory::{FAMILY_COUNT, PROBE_COUNT, THEORY_COUNT, Theory, TheoryId, VARIANT_COUNT};

/// Probe channel names, indexed by `Theory::probe`.
pub const PROBE_CHANNELS: [&str; PROBE_COUNT] = [
    "gravitational",
    "cosmological",
    "quantum",
    "particle",
    "tabletop",
];

/// How accessible a probe channel is, in `[0, 1]` (heuristic).
pub const PROBE_TESTABILITY: [f32; PROBE_COUNT] = [0.80, 0.70, 0.55, 0.75, 0.90];

/// Relative cost tier of a probe channel, 1 (cheapest) to 4 (most expensive).
pub const PROBE_COST: [u8; PROBE_COUNT] = [3, 2, 3, 4, 1];

/// Later variants are refinements of earlier ones, so their prior decays
/// linearly and their expected information gain shrinks.
pub const VARIANT_PRIOR_DECAY: f32 = 0.04;
pub const VARIANT_INFO_BASE: f32 = 0.9;
pub const VARIANT_INFO_STEP: f32 = 0.1;

/// One research family and its static content.
pub struct FamilySpec {
    pub name: &'static str,
    pub domain: &'static str,
    pub prior: f32,
    pub variants: [&'static str; VARIANT_COUNT],
    pub probes: [&'static str; PROBE_COUNT],
}

/// The 25 families. Order defines the catalog id layout.
pub static FAMILIES: [FamilySpec; FAMILY_COUNT] = [
    FamilySpec {
        name: "RS1 warped brane",
        domain: "extra dimensions",
        prior: 0.55,
        variants: [
            "TeV-scale warped dimension",
            "stabilized Goldberger-Wise radion",
            "two-brane gauge hierarchy",
            "bulk Standard Model fields",
            "warped dark sector",
            "radion-driven inflation",
            "non-factorizable metric with backreaction",
            "brane-localized gravity corrections",
        ],
        probes: [
            "KK graviton resonances in the TeV range",
            "radion contribution to the tensor spectrum",
            "warped-to-4D transfer suppressed as exp(-k z)",
            "bulk fermion mass hierarchies across the brane",
            "sub-millimetre deviations in short-range gravity",
        ],
    },
    FamilySpec {
        name: "RS2 warped brane",
        domain: "extra dimensions",
        prior: 0.50,
        variants: [
            "single brane in infinite AdS",
            "graviton zero-mode localization",
            "massive KK continuum",
            "self-tuning brane tension",
            "AdS curvature from bulk vacuum energy",
            "black-hole brane merger",
            "radion as dark energy",
            "warped inflaton perturbations",
        ],
        probes: [
            "continuum KK corrections to Newton's law",
            "late-time acceleration from brane tension",
            "4D Planck mass from the AdS volume",
            "graviton decay into brane species",
            "missing-energy signals at colliders",
        ],
    },
    FamilySpec {
        name: "DGP braneworld",
        domain: "extra dimensions",
        prior: 0.45,
        variants: [
            "self-accelerating branch",
            "normal branch with a crossover scale",
            "galileon decoupling limit",
            "brane-induced gravity at Mpc scales",
            "matter confined to the brane",
            "quasi-dilaton stabilization",
            "cascading gravity",
            "bulk cosmological constant",
        ],
        probes: [
            "5D 1/r^2 force at sub-Mpc scales",
            "self-acceleration without vacuum energy",
            "van Dam-Veltman-Zakharov tension",
            "anomalous growth of structure",
            "gravitational leakage in planetary orbits",
        ],
    },
    FamilySpec {
        name: "Ekpyrotic cyclic universe",
        domain: "early universe",
        prior: 0.55,
        variants: [
            "two-brane collision",
            "entropic mechanism for perturbations",
            "cyclic turnaround with dark energy",
            "ghost-free ekpyrotic potential",
            "mirage cosmology on a moving brane",
            "brane-gas mediation",
            "non-singular bounce with kinetic dominance",
            "cyclic attractor in phase space",
        ],
        probes: [
            "red tensor tilt with no trans-Planckian modes",
            "adiabatic perturbations from a contracting phase",
            "scale-invariant entropic spectrum",
            "baryon asymmetry at the bounce",
            "gravitational waves from the collision",
        ],
    },
    FamilySpec {
        name: "Everett many-worlds",
        domain: "quantum foundations",
        prior: 0.60,
        variants: [
            "branching from decoherence",
            "relative-state basis dependence",
            "quantum suicide thought experiment",
            "Born rule from envariance",
            "post-decoherence macro-objects",
            "branch-counting measure problem",
            "decoherent histories formulation",
            "quantum Darwinism of records",
        ],
        probes: [
            "interference visibility lost exactly at decoherence",
            "branch weights from environment entanglement",
            "no-signalling across branches",
            "record redundancy in the environment",
            "laboratory decoherence timescales",
        ],
    },
    FamilySpec {
        name: "de Broglie-Bohm pilot wave",
        domain: "quantum foundations",
        prior: 0.35,
        variants: [
            "non-equilibrium Born-rule relaxation",
            "Bohmian trajectories in a brane gas",
            "pilot wave with a quantum potential",
            "relativistic Bohm-Dirac model",
            "Bohmian field theory in the bulk",
            "subquantum measurement noise",
            "trajectory-based cosmology",
            "contextuality of brane positions",
        ],
        probes: [
            "preferred-frame signatures in the CMB",
            "anomalous trajectory bunching",
            "subquantum relaxation to the Born rule",
            "instantaneous brane-position influence",
            "tabletop trajectory deviations",
        ],
    },
    FamilySpec {
        name: "GRW spontaneous collapse",
        domain: "quantum foundations",
        prior: 0.30,
        variants: [
            "standard GRW rate",
            "CSL mass-proportional collapse",
            "collapse with a gravitational trigger",
            "dissipative CSL",
            "relativistic collapse model",
            "collapse-induced heating",
            "collapse in the dark sector",
            "objective collapse at brane collisions",
        ],
        probes: [
            "spontaneous radiation from collapse",
            "decoherence beyond quantum mechanics",
            "mass-density collapse in the CMB",
            "anomalous heating in cryogenic experiments",
            "interferometric decoherence at large mass",
        ],
    },
    FamilySpec {
        name: "String landscape",
        domain: "multiverse",
        prior: 0.50,
        variants: [
            "flux compactification vacua",
            "KKLT stabilization",
            "large-volume scenario",
            "anthropic selection of vacuum energy",
            "landscape tunneling rates",
            "supersymmetric landscape",
            "string gas cosmology",
            "swampland constraints",
        ],
        probes: [
            "discretuum of vacuum energies",
            "tunneling suppression between vacua",
            "distribution of cosmological constants",
            "gravitino masses from flux choices",
            "moduli-mediated forces",
        ],
    },
    FamilySpec {
        name: "Eternal inflation",
        domain: "multiverse",
        prior: 0.55,
        variants: [
            "false-vacuum eternal inflation",
            "chaotic eternal inflation",
            "slow-roll eternal inflation",
            "inflaton landscape with an attractor",
            "spectator field during inflation",
            "warm eternal inflation",
            "eternal inflation in the dark sector",
            "reheating after eternal inflation",
        ],
        probes: [
            "fractal bubble geometry",
            "globally infinite volume measure problem",
            "Boltzmann-brain suppression",
            "CMB bubble-collision signatures",
            "distribution of graceful exit",
        ],
    },
    FamilySpec {
        name: "Bubble-nucleation multiverse",
        domain: "multiverse",
        prior: 0.50,
        variants: [
            "Coleman-De Luccia tunneling",
            "Hawking-Moss instanton",
            "bubble wall in the dark sector",
            "open-FRW bubble interior",
            "collision with an observable disk",
            "nucleation during inflation",
            "false vacuum with gravity",
            "metastable brane vacua",
        ],
        probes: [
            "CMB cold spot from a bubble collision",
            "open-universe curvature",
            "bubble-wall gravitational waves",
            "distribution of vacua after tunneling",
            "domain-wall spectrum",
        ],
    },
    FamilySpec {
        name: "Conformal cyclic cosmology",
        domain: "multiverse",
        prior: 0.25,
        variants: [
            "conformal rescaling at infinity",
            "erebon dark matter",
            "Hawking points from prior aeons",
            "massless crossover",
            "black-hole evaporation endpoints",
            "conformal anomaly matching",
            "cyclic entropy reset",
            "CCC with a cosmological constant",
        ],
        probes: [
            "concentric circles in the CMB",
            "Hawking-point temperature spectrum",
            "no trans-Planckian problem",
            "erebon-like dark-matter signals",
            "entropy budget across aeons",
        ],
    },
    FamilySpec {
        name: "Holographic multiverse",
        domain: "multiverse",
        prior: 0.30,
        variants: [
            "multiverse in AdS/CFT",
            "boundary CFT with many vacua",
            "holographic bubble",
            "transparent boundary conditions",
            "entanglement wedges across sectors",
            "holographic dark energy",
            "dS/CFT dual of the multiverse",
            "island formula for baby universes",
        ],
        probes: [
            "boundary entropy accounting",
            "holographic entanglement spectrum",
            "non-locality of bulk observables",
            "CFT operator spectrum of the multiverse",
            "Page curve in a closed universe",
        ],
    },
    FamilySpec {
        name: "Mirror matter",
        domain: "hidden sectors",
        prior: 0.35,
        variants: [
            "exact mirror sector",
            "broken mirror symmetry",
            "mirror baryons as dark matter",
            "mirror photon kinetic mixing",
            "mirror inflation",
            "mirror sector on its own brane",
            "neutral mirror atoms",
            "mirror stars",
        ],
        probes: [
            "orthopositronium invisible decays",
            "mirror neutron oscillation",
            "kinetic-mixing epsilon bounds",
            "mirror supernova cooling",
            "tabletop mirror-matter searches",
        ],
    },
    FamilySpec {
        name: "Twin Higgs",
        domain: "hidden sectors",
        prior: 0.35,
        variants: [
            "Z2 twin sector",
            "mirror top partners",
            "twin electroweak breaking",
            "cosmological twin sector",
            "twin dark radiation",
            "twin Higgs with a warped UV",
            "hard Z2 breaking",
            "twin glueballs",
        ],
        probes: [
            "delta N_eff from twin radiation",
            "naturalness of the Higgs mass",
            "twin Higgs invisible width",
            "twin glueball dark matter",
            "stopped twin particles at colliders",
        ],
    },
    FamilySpec {
        name: "Dark-sector copies",
        domain: "hidden sectors",
        prior: 0.40,
        variants: [
            "mirror QCD with a dark photon",
            "dark sector on its own brane",
            "multifield dark matter",
            "dark radiation decoupled at recombination",
            "dark atoms",
            "dark-sector phase transition",
            "dark electromagnetism",
            "dark matter from another universe",
        ],
        probes: [
            "self-interacting dark-matter cores",
            "delta N_eff",
            "dark acoustic oscillations",
            "dark-atom spectroscopy",
            "direct-detection recoil spectrum",
        ],
    },
    FamilySpec {
        name: "Bouncing cosmology",
        domain: "early universe",
        prior: 0.45,
        variants: [
            "matter-bounce cosmology",
            "ekpyrotic bounce",
            "loop-quantum-cosmic bounce",
            "ghost-free galileon bounce",
            "bounce with a vector field",
            "bounce from a brane collision",
            "non-singular black-hole bounce",
            "bounce with torsion",
        ],
        probes: [
            "large-scale power suppression",
            "tensor perturbations through the bounce",
            "magnetic-field amplification",
            "bounce-produced gravitational waves",
            "pre-Big-Bang black-hole remnants",
        ],
    },
    FamilySpec {
        name: "No-boundary wavefunction",
        domain: "quantum cosmology",
        prior: 0.30,
        variants: [
            "Hartle-Hawking instanton",
            "Vilenkin tunneling wavefunction",
            "de Sitter minisuperspace",
            "no-boundary with a scalar field",
            "Wheeler-DeWitt superspace",
            "no-boundary with a brane",
            "complex saddle points",
            "no-boundary measure for the landscape",
        ],
        probes: [
            "low tensor-to-scalar ratio",
            "initial condition for inflation",
            "probability distribution of vacuum energy",
            "no past boundary in the CMB",
            "minisuperspace wavefunction",
        ],
    },
    FamilySpec {
        name: "Superspace quantum cosmology",
        domain: "quantum cosmology",
        prior: 0.25,
        variants: [
            "Wheeler-DeWitt equation",
            "mini-superspace reduction",
            "supersymmetric quantum cosmology",
            "quantum Bianchi IX",
            "loop quantum cosmology",
            "third-quantized universe",
            "superspace with a brane coordinate",
            "decoherent histories in superspace",
        ],
        probes: [
            "avoidance of the Big Bang singularity",
            "inflation from quantum cosmology",
            "sharp predictions in minisuperspace",
            "anisotropy suppression",
            "wavefunction interference in superspace",
        ],
    },
    FamilySpec {
        name: "Black-hole baby universes",
        domain: "multiverse",
        prior: 0.20,
        variants: [
            "black-hole interior as a new universe",
            "cosmological natural selection",
            "wormhole-mediated universes",
            "baby universe from a bounce",
            "Hawking radiation as a parent-child link",
            "brane-black-hole offspring",
            "multiverse from primordial black holes",
            "offspring with different coupling constants",
        ],
        probes: [
            "mass spectrum of parent black holes",
            "coupling-constant distribution",
            "gravitational-wave echoes from the horizon",
            "dark matter from primordial black holes",
            "remnant signatures",
        ],
    },
    FamilySpec {
        name: "Decoherence and quantum Darwinism",
        domain: "quantum foundations",
        prior: 0.45,
        variants: [
            "environment-induced superselection",
            "pointer states in a brane gas",
            "redundant records",
            "decoherence in the CMB",
            "quantum discord without decoherence",
            "decoherent histories and the branching measure",
            "spectator decoherence in the bulk",
            "classicality from coarse-graining",
        ],
        probes: [
            "einselection of pointer states",
            "redundancy of records in the environment",
            "apparent collapse without collapse",
            "decoherence rate in gravitational fields",
            "classicalization of brane positions",
        ],
    },
    FamilySpec {
        name: "Thick-brane stack",
        domain: "extra dimensions",
        prior: 0.45,
        variants: [
            "thick brane with a domain wall",
            "three or more parallel branes",
            "brane stack with unequal tensions",
            "thick brane with a bulk scalar",
            "multi-brane with inter-brane gravity",
            "warped thick brane",
            "brane gas with screening",
            "nested branes",
        ],
        probes: [
            "screened 5D transfer exp(-sqrt(k^2+m^2) z)",
            "discrete graviton spectrum from the stack",
            "cross-brane tidal force",
            "bulk scalar profile on the brane",
            "short-range gravity from the stack",
        ],
    },
    FamilySpec {
        name: "Axion landscape",
        domain: "particle cosmology",
        prior: 0.35,
        variants: [
            "axion monodromy",
            "N-flation with many axions",
            "axion landscape with a discrete symmetry",
            "axion dark matter from the decay constant",
            "axionic extra dimension",
            "axion relaxation of the cosmological constant",
            "axion-instanton gas",
            "axion domain walls across sectors",
        ],
        probes: [
            "isocurvature perturbations",
            "axion spectral line in the dark sector",
            "monodromy oscillations in the CMB",
            "domain-wall gravitational waves",
            "fifth-force bounds on the axion",
        ],
    },
    FamilySpec {
        name: "Vacuum decay",
        domain: "particle cosmology",
        prior: 0.30,
        variants: [
            "false vacuum with gravity",
            "decay of the electroweak vacuum",
            "vacuum decay seeded by black holes",
            "decay in the landscape",
            "true-vacuum bubble in our horizon",
            "dark-sector vacuum decay",
            "vacuum decay at finite temperature",
            "decay with a brane-localized term",
        ],
        probes: [
            "Higgs vacuum instability bounds",
            "black-hole-seeded decay rate",
            "bubble-wall gravitational waves",
            "unstable dark-energy equation of state",
            "metastability of the current vacuum",
        ],
    },
    FamilySpec {
        name: "Anthropic measure",
        domain: "multiverse",
        prior: 0.40,
        variants: [
            "causal patch measure",
            "light-cone time cutoff",
            "scale-factor cutoff",
            "watcher measure",
            "reheating volume measure",
            "anthropic weighting by observers",
            "diamond measure",
            "stationary measure",
        ],
        probes: [
            "prediction for the dark-energy density",
            "probability of the CMB temperature",
            "coupling-constant distributions",
            "Boltzmann-brain suppression",
            "typicality of our Hubble volume",
        ],
    },
    FamilySpec {
        name: "Interacting braneworld",
        domain: "extra dimensions",
        prior: 0.50,
        variants: [
            "screened Poisson bulk with warp mass",
            "two-brane tidal coupling",
            "bulk leakage with finite brane thickness",
            "Gaussian brane profile",
            "coupled brane N-body",
            "bulk with a radion mode",
            "asymmetric brane tensions",
            "time-dependent warp factor",
        ],
        probes: [
            "leaked-field spectrum exp(-2 sqrt(k^2+m^2) z)",
            "cross-brane orbital precession",
            "joint two-brane energy",
            "blind tidal-tensor reconstruction",
            "short-range force from the bulk zero mode",
        ],
    },
];

/// Build one theory record from its triple.
pub fn build(family: u8, variant: u8, probe: u8) -> Theory {
    let spec = &FAMILIES[family as usize];
    let prior = spec.prior * (1.0 - VARIANT_PRIOR_DECAY * variant as f32);
    let info_gain = VARIANT_INFO_BASE - VARIANT_INFO_STEP * variant as f32;
    Theory::new(
        family,
        variant,
        probe,
        prior,
        PROBE_TESTABILITY[probe as usize],
        info_gain,
        PROBE_COST[probe as usize],
    )
}

/// Decode a linear catalog index into a theory record.
pub fn theory_from_index(index: usize) -> Theory {
    debug_assert!(index < THEORY_COUNT);
    let probe = (index % PROBE_COUNT) as u8;
    let rest = index / PROBE_COUNT;
    let variant = (rest % VARIANT_COUNT) as u8;
    let family = (rest / VARIANT_COUNT) as u8;
    build(family, variant, probe)
}

/// Look up a theory by id, or `None` if out of range.
pub fn theory(id: TheoryId) -> Option<Theory> {
    let index = id as usize;
    (index < THEORY_COUNT).then(|| theory_from_index(index))
}

/// The whole catalog as a zero-allocation iterator.
pub fn all_theories() -> impl Iterator<Item = Theory> {
    (0..THEORY_COUNT).map(theory_from_index)
}

impl Theory {
    pub fn family_spec(self) -> &'static FamilySpec {
        &FAMILIES[self.family as usize]
    }

    pub fn variant_name(self) -> &'static str {
        self.family_spec().variants[self.variant as usize]
    }

    pub fn prediction(self) -> &'static str {
        self.family_spec().probes[self.probe as usize]
    }

    pub fn channel(self) -> &'static str {
        PROBE_CHANNELS[self.probe as usize]
    }

    /// The hypothesis itself, without the catalog id: this is what the
    /// uniqueness audit checks, so uniqueness cannot be satisfied trivially
    /// by the id prefix.
    pub fn semantic_description(self) -> String {
        format!(
            "{} / {} | {}: {}",
            self.family_spec().name,
            self.variant_name(),
            self.channel(),
            self.prediction()
        )
    }
}

impl fmt::Display for Theory {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "#{:04} {} / {} | {}: {}",
            self.id,
            self.family_spec().name,
            self.variant_name(),
            self.channel(),
            self.prediction()
        )
    }
}

/// Aggregate catalog invariants, used by `pu verify` and the tests.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CatalogStats {
    pub theories: usize,
    pub unique_ids: usize,
    pub unique_descriptions: usize,
    pub per_family: [usize; FAMILY_COUNT],
    pub per_variant: [usize; VARIANT_COUNT],
    pub per_probe: [usize; PROBE_COUNT],
}

/// Check the catalog end to end. Allocates the description set, so it is a
/// verification path, not part of the low-memory hot path.
pub fn audit() -> CatalogStats {
    use std::collections::HashSet;

    let mut ids = HashSet::with_capacity(THEORY_COUNT);
    let mut descriptions = HashSet::with_capacity(THEORY_COUNT);
    let mut per_family = [0usize; FAMILY_COUNT];
    let mut per_variant = [0usize; VARIANT_COUNT];
    let mut per_probe = [0usize; PROBE_COUNT];
    let mut theories = 0usize;

    for t in all_theories() {
        theories += 1;
        ids.insert(t.id);
        descriptions.insert(t.semantic_description());
        per_family[t.family as usize] += 1;
        per_variant[t.variant as usize] += 1;
        per_probe[t.probe as usize] += 1;
    }

    CatalogStats {
        theories,
        unique_ids: ids.len(),
        unique_descriptions: descriptions.len(),
        per_family,
        per_variant,
        per_probe,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exactly_one_thousand_unique_hypotheses() {
        let stats = audit();
        assert_eq!(stats.theories, 1000);
        assert_eq!(stats.unique_ids, 1000);
        assert_eq!(stats.unique_descriptions, 1000);
        assert_eq!(stats.per_family, [40; FAMILY_COUNT]);
        assert_eq!(stats.per_variant, [125; VARIANT_COUNT]);
        assert_eq!(stats.per_probe, [200; PROBE_COUNT]);
    }

    #[test]
    fn ids_are_dense_and_ordered() {
        for (i, t) in all_theories().enumerate() {
            assert_eq!(t.id as usize, i);
            assert_eq!(theory(t.id), Some(t));
        }
        assert_eq!(theory(1000), None);
    }

    #[test]
    fn family_names_and_local_strings_are_unique() {
        use std::collections::HashSet;
        let mut names = HashSet::new();
        for fam in &FAMILIES {
            assert!(names.insert(fam.name), "duplicate family {}", fam.name);
            let mut variants = HashSet::new();
            for v in fam.variants {
                assert!(variants.insert(v), "{} duplicate variant {}", fam.name, v);
            }
            let mut probes = HashSet::new();
            for p in fam.probes {
                assert!(probes.insert(p), "{} duplicate probe {}", fam.name, p);
            }
        }
        assert_eq!(names.len(), FAMILY_COUNT);
    }

    #[test]
    fn weights_are_in_range() {
        for t in all_theories() {
            assert!((0.0..=1.0).contains(&t.prior), "{t}");
            assert!((0.0..=1.0).contains(&t.testability), "{t}");
            assert!((0.0..=1.0).contains(&t.info_gain), "{t}");
            assert!((1..=4).contains(&t.cost_tier), "{t}");
        }
    }

    #[test]
    fn display_is_self_describing() {
        let t = theory_from_index(0);
        let s = format!("{t}");
        assert!(s.starts_with("#0000 RS1 warped brane / TeV-scale warped dimension"));
        assert!(s.contains("gravitational: KK graviton resonances"));
        assert!(s.len() < 200);
    }
}
