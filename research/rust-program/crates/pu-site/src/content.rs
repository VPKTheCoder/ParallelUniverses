//! Editorial content for the site: one note per family and the verified
//! reference table.
//!
//! Every reference below was checked against the arXiv API, Crossref or
//! OpenAlex on 2026-12-17: exact title, authors and year were read back from
//! the metadata service. No citation is from memory alone. The `source`
//! field is either an arXiv id or a journal reference returned by the
//! metadata service.

use pu_core::theory::FAMILY_COUNT;

/// Sentinel for references that do not belong to one family.
pub const GENERAL: u8 = u8::MAX;

#[derive(Clone, Copy, Debug)]
pub struct Reference {
    /// Family index, or [`GENERAL`].
    pub family: u8,
    pub authors: &'static str,
    pub year: u16,
    pub title: &'static str,
    pub source: &'static str,
    pub url: &'static str,
}

/// Two or three sentences per family, in the same order as `FAMILIES`.
pub static NOTES: [&str; FAMILY_COUNT] = [
    // 0 RS1
    "The original warped braneworld: two branes bound the ends of an anti-de Sitter slice, and the metric's exponential warp factor turns a Planck-scale fundamental mass into TeV-scale physics on our brane. The hierarchy between gravity and the other forces becomes geometry rather than a mysterious small number. Variants differ in how the brane separation is stabilized and what propagates in the bulk.",
    // 1 RS2
    "Randall and Sundrum's second model keeps a single brane in an infinite AdS bulk. Even with no compact dimension, the graviton zero mode is localized near the brane and reproduces four-dimensional gravity at long distances, while a continuum of massive Kaluza-Klein modes corrects it at short distances. It is the cleanest braneworld example of gravity being trapped geometrically.",
    // 2 DGP
    "The Dvali-Gabadadze-Porrati model puts a four-dimensional Einstein-Hilbert term on a brane embedded in five-dimensional Minkowski space. A crossover scale separates 4D gravity at short distances from 5D behavior at large distances, which also suggests a self-accelerating branch. Its scalar sector exhibits the van Dam-Veltman-Zakharov tension and requires screening mechanisms such as the galileon.",
    // 3 Ekpyrotic
    "Instead of a Big Bang singularity, a contracting phase ends in a brane collision that reheats the universe. The ekpyrotic mechanism produces scale-invariant perturbations from entropic modes during contraction, making a red tensor spectrum a generic prediction. The cyclic version alternates contraction, bounce and accelerated expansion indefinitely.",
    // 4 Everett
    "Many-worlds is the minimal reading of quantum mechanics: the wavefunction never collapses, and decoherence splits the description into effectively classical branches. The hard problems are the preferred-basis question and deriving the Born rule from the formalism. It is an interpretation of the same mathematics, not a new force or field.",
    // 5 Bohm
    "Pilot-wave theory adds definite particle positions guided by the wavefunction through a quantum potential. It reproduces all quantum predictions when the initial positions follow the Born distribution, and its non-equilibrium corrections are in principle measurable. Relativistic extensions are the delicate part.",
    // 6 GRW
    "Objective collapse models make the wavefunction physically collapse at random, with a rate that grows with mass or spread. This addresses the measurement problem without branches, but predicts tiny, testable deviations from quantum mechanics: anomalous heating, spontaneous radiation and decoherence in massive interferometry.",
    // 7 String landscape
    "String compactifications appear to admit an enormous number of vacua with different low-energy constants. The landscape turns that count into a probability distribution weighted by an as-yet-unspecified measure. It is less a single theory than a framework for asking anthropic and statistical questions.",
    // 8 Eternal inflation
    "Once inflation starts, quantum fluctuations can keep it going in some regions forever, producing an endlessly branching set of thermalized bubbles. This makes the universe globally infinite and forces every prediction through a measure. The measure problem, not the inflation dynamics, is the central difficulty.",
    // 9 Bubble nucleation
    "A metastable vacuum decays by nucleating bubbles of lower-energy vacuum, described by Coleman-De Luccia instantons. In a multiverse, our observable universe could be one such bubble, and collisions with other bubbles could leave imprints in the cosmic microwave background. The mathematics is standard; the observational signatures are subtle and model-dependent.",
    // 10 CCC
    "Penrose's conformal cyclic cosmology identifies the infinitely distant future of one aeon with the big bang of the next, after a conformal rescaling that erases mass scales. It predicts faint concentric structures and Hawking points in the CMB. The claimed circle detections are disputed, and the prior here reflects that.",
    // 11 Holographic
    "Holography suggests that a multiverse of bulk geometries is dual to a single boundary quantum theory. Different eternal-inflation patches then become different states or sectors of one conformal field theory. This is a framework for making multiverse measures well-defined rather than a concrete model.",
    // 12 Mirror matter
    "A hidden sector related to ours by a mirror symmetry would contain its own photons, baryons and stars. If the mirror photon mixes kinetically with ours, the sectors can interact feebly, giving dark matter, extra radiation and possible laboratory signals. It is one of the more concrete other-universe ideas because it makes contact with experiment.",
    // 13 Twin Higgs
    "The twin Higgs protects the Standard Model Higgs mass by extending the symmetry to a mirror sector whose top partners cancel the quadratic divergence. Cosmology then includes a twin plasma, twin radiation contributing to N_eff and possible twin glueball dark matter. It is a naturalness idea that doubles the particle content rather than invoking supersymmetry.",
    // 14 Dark-sector copies
    "A hidden sector can contain its own gauge forces, matter and phase transitions. Depending on its temperature and couplings, it appears as dark radiation, self-interacting dark matter, dark acoustic oscillations or a dark photon line. These are parallel universes only in a loose sense: sectors sharing spacetime but not forces.",
    // 15 Bouncing
    "A bounce replaces the initial singularity with a contraction-to-expansion transition. Different implementations use matter, ekpyrotic fields, loop quantum cosmology or galileon dynamics. Bounces generically source tensor perturbations and can suppress large-scale power, so they are constrained by the cosmic microwave background.",
    // 16 No-boundary
    "The Hartle-Hawking proposal defines the wavefunction of the universe by a path integral over compact Euclidean geometries with no boundary. It predicts a gentle start for inflation, but the probability measure over universes is subtle and depends on the integration contour. Vilenkin's tunneling proposal is the main alternative.",
    // 17 Superspace quantum cosmology
    "This family quantizes the geometry of the universe itself: the wavefunction lives on superspace, the space of all three-geometries. Mini-superspace truncations give tractable models, while loop quantum cosmology replaces the big-bang singularity with a bounce. Predictions are sharpest in those reduced models.",
    // 18 Black-hole baby universes
    "If black-hole interiors or bounces nucleate new regions, the universe could reproduce with varying constants. Cosmological natural selection argues that black-hole production selects parameters like a fitness function. The idea is speculative but makes a statistical prediction for coupling constants.",
    // 19 Decoherence
    "Decoherence explains why quantum superpositions become effectively classical: the environment records pointer states, and different branches no longer interfere. Quantum Darwinism adds that many copies of the same record make a fact objective to observers. It is the physical mechanism behind both Everettian branching and apparent collapse.",
    // 20 Thick-brane stack
    "A stack of several thick branes generalizes the two-brane model: each brane has a finite profile, and bulk fields mediate interactions between them. The spectrum contains discrete graviton modes and a screened transfer function for cross-brane forces. This is the closest family to the parent repository's toy model.",
    // 21 Axion landscape
    "Many axion fields with different decay constants and potentials form a landscape of minima. Axions are attractive because a single field can be dark matter, drive inflation or relax the cosmological constant, depending on the potential. The axion spectrum and isocurvature perturbations are the main observables.",
    // 22 Vacuum decay
    "Our vacuum may be metastable. Quantum tunneling to a lower vacuum would destroy everything at the speed of light, but the lifetime can be vastly longer than the age of the universe. The Higgs instability calculation and black-hole-seeded decay connect this family to real particle physics.",
    // 23 Anthropic measure
    "Anthropic reasoning conditions a multiverse distribution on the existence of observers. Weinberg's bound on the cosmological constant was its first quantitative success. The difficulty is that different measures give different answers, so the reasoning is only as good as the measure; this family is explicitly about that ambiguity.",
    // 24 Interacting braneworld
    "This is the parent repository's own model: two 3-branes separated in a fifth dimension, coupled by a screened 5D Poisson field. The transverse Fourier transfer is exp(-sqrt(k^2+m^2) z), so the bulk exponentially suppresses and low-pass filters cross-brane forces. Orbital precession and blind tidal reconstruction are the observables studied so far.",
];

/// A one-line scientific status for a family, synthesized from the five
/// independent reviews and the parent model's own caveats. It is a judgment,
/// not a measurement, and its tag class is purely presentational.
#[derive(Clone, Copy, Debug)]
pub struct FamilyStatus {
    pub label: &'static str,
    /// Existing tag class used to render it.
    pub tag: &'static str,
}

pub const STATUS_NOTE: &str =
    "Status is a synthesis of the five independent reviews; it is a judgment, not a measurement.";

/// Status per family, in `FAMILIES` order.
pub static STATUS: [FamilyStatus; FAMILY_COUNT] = [
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 0 RS1
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 1 RS2
    FamilyStatus {
        label: "core disfavoured",
        tag: "tag-amber",
    }, // 2 DGP
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 3 Ekpyrotic
    FamilyStatus {
        label: "interpretation",
        tag: "tag-amber",
    }, // 4 Everett
    FamilyStatus {
        label: "interpretation",
        tag: "tag-amber",
    }, // 5 Bohm
    FamilyStatus {
        label: "testable modification",
        tag: "tag-amber",
    }, // 6 GRW
    FamilyStatus {
        label: "measure-limited",
        tag: "tag-plain",
    }, // 7 Landscape
    FamilyStatus {
        label: "measure-limited",
        tag: "tag-plain",
    }, // 8 Eternal inflation
    FamilyStatus {
        label: "measure-limited",
        tag: "tag-plain",
    }, // 9 Bubble multiverse
    FamilyStatus {
        label: "fringe / disputed",
        tag: "tag-rose",
    }, // 10 CCC
    FamilyStatus {
        label: "speculative framework",
        tag: "tag-plain",
    }, // 11 Holographic
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 12 Mirror
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 13 Twin Higgs
    FamilyStatus {
        label: "established subject",
        tag: "tag-green",
    }, // 14 Dark sector
    FamilyStatus {
        label: "constrained",
        tag: "tag-blue",
    }, // 15 Bouncing
    FamilyStatus {
        label: "speculative framework",
        tag: "tag-plain",
    }, // 16 No-boundary
    FamilyStatus {
        label: "speculative framework",
        tag: "tag-plain",
    }, // 17 Superspace
    FamilyStatus {
        label: "highly speculative",
        tag: "tag-plain",
    }, // 18 Baby universes
    FamilyStatus {
        label: "established physics",
        tag: "tag-green",
    }, // 19 Decoherence
    FamilyStatus {
        label: "model-building framework",
        tag: "tag-plain",
    }, // 20 Thick brane
    FamilyStatus {
        label: "established subject",
        tag: "tag-green",
    }, // 21 Axion
    FamilyStatus {
        label: "established mechanism",
        tag: "tag-green",
    }, // 22 Vacuum decay
    FamilyStatus {
        label: "measure-limited",
        tag: "tag-plain",
    }, // 23 Anthropic measure
    FamilyStatus {
        label: "toy model",
        tag: "tag-plain",
    }, // 24 Interacting braneworld
];

/// The reference table. `family` indexes `FAMILIES`; `GENERAL` entries are
/// shown on the method page.
pub static REFERENCES: &[Reference] = &[
    Reference {
        family: 0,
        authors: "Randall & Sundrum",
        year: 1999,
        title: "A Large Mass Hierarchy from a Small Extra Dimension",
        source: "arXiv:hep-ph/9905221",
        url: "https://arxiv.org/abs/hep-ph/9905221",
    },
    Reference {
        family: 1,
        authors: "Randall & Sundrum",
        year: 1999,
        title: "An Alternative to Compactification",
        source: "arXiv:hep-th/9906064",
        url: "https://arxiv.org/abs/hep-th/9906064",
    },
    Reference {
        family: 2,
        authors: "Dvali, Gabadadze & Porrati",
        year: 2000,
        title: "4D Gravity on a Brane in 5D Minkowski Space",
        source: "arXiv:hep-th/0005016",
        url: "https://arxiv.org/abs/hep-th/0005016",
    },
    Reference {
        family: 3,
        authors: "Khoury, Ovrut, Steinhardt & Turok",
        year: 2001,
        title: "The Ekpyrotic Universe: Colliding Branes and the Origin of the Hot Big Bang",
        source: "arXiv:hep-th/0103239",
        url: "https://arxiv.org/abs/hep-th/0103239",
    },
    Reference {
        family: 3,
        authors: "Steinhardt & Turok",
        year: 2001,
        title: "Cosmic Evolution in a Cyclic Universe",
        source: "arXiv:hep-th/0111098",
        url: "https://arxiv.org/abs/hep-th/0111098",
    },
    Reference {
        family: 4,
        authors: "Everett",
        year: 1957,
        title: r#""Relative State" Formulation of Quantum Mechanics"#,
        source: "Rev. Mod. Phys. 29, 454",
        url: "https://doi.org/10.1103/RevModPhys.29.454",
    },
    Reference {
        family: 5,
        authors: "Bohm",
        year: 1952,
        title: r#"A Suggested Interpretation of the Quantum Theory in Terms of "Hidden" Variables. I"#,
        source: "Phys. Rev. 85, 166",
        url: "https://doi.org/10.1103/PhysRev.85.166",
    },
    Reference {
        family: 6,
        authors: "Ghirardi, Rimini & Weber",
        year: 1986,
        title: "Unified dynamics for microscopic and macroscopic systems",
        source: "Phys. Rev. D 34, 470",
        url: "https://doi.org/10.1103/PhysRevD.34.470",
    },
    Reference {
        family: 6,
        authors: "Bassi & Ghirardi",
        year: 2003,
        title: "Dynamical Reduction Models",
        source: "arXiv:quant-ph/0302164",
        url: "https://arxiv.org/abs/quant-ph/0302164",
    },
    Reference {
        family: 7,
        authors: "Susskind",
        year: 2003,
        title: "The Anthropic Landscape of String Theory",
        source: "arXiv:hep-th/0302219",
        url: "https://arxiv.org/abs/hep-th/0302219",
    },
    Reference {
        family: 7,
        authors: "Bousso & Polchinski",
        year: 2000,
        title: "Quantization of Four-form Fluxes and Dynamical Neutralization of the Cosmological Constant",
        source: "arXiv:hep-th/0004134",
        url: "https://arxiv.org/abs/hep-th/0004134",
    },
    Reference {
        family: 8,
        authors: "Guth",
        year: 2007,
        title: "Eternal inflation and its implications",
        source: "arXiv:hep-th/0702178",
        url: "https://arxiv.org/abs/hep-th/0702178",
    },
    Reference {
        family: 8,
        authors: "Vilenkin",
        year: 1983,
        title: "Birth of inflationary universes",
        source: "Phys. Rev. D 27, 2848",
        url: "https://doi.org/10.1103/PhysRevD.27.2848",
    },
    Reference {
        family: 9,
        authors: "Coleman",
        year: 1977,
        title: "Fate of the false vacuum: Semiclassical theory",
        source: "Phys. Rev. D 15, 2929",
        url: "https://doi.org/10.1103/PhysRevD.15.2929",
    },
    Reference {
        family: 9,
        authors: "Coleman & De Luccia",
        year: 1980,
        title: "Gravitational effects on and of vacuum decay",
        source: "Phys. Rev. D 21, 3305",
        url: "https://doi.org/10.1103/PhysRevD.21.3305",
    },
    Reference {
        family: 9,
        authors: "Kleban",
        year: 2011,
        title: "Cosmic Bubble Collisions",
        source: "arXiv:1107.2593",
        url: "https://arxiv.org/abs/1107.2593",
    },
    Reference {
        family: 10,
        authors: "Gurzadyan & Penrose",
        year: 2010,
        title: "Concentric circles in WMAP data may provide evidence of violent pre-Big-Bang activity",
        source: "arXiv:1011.3706",
        url: "https://arxiv.org/abs/1011.3706",
    },
    Reference {
        family: 10,
        authors: "Wehus & Eriksen",
        year: 2010,
        title: "A search for concentric circles in the 7-year WMAP temperature sky maps",
        source: "arXiv:1012.1268",
        url: "https://arxiv.org/abs/1012.1268",
    },
    Reference {
        family: 11,
        authors: "Garriga & Vilenkin",
        year: 2008,
        title: "Holographic Multiverse",
        source: "arXiv:0809.4257",
        url: "https://arxiv.org/abs/0809.4257",
    },
    Reference {
        family: 11,
        authors: "Maldacena",
        year: 1997,
        title: "The Large N Limit of Superconformal Field Theories and Supergravity",
        source: "arXiv:hep-th/9711200",
        url: "https://arxiv.org/abs/hep-th/9711200",
    },
    Reference {
        family: 12,
        authors: "Foot",
        year: 2007,
        title: "Mirror dark matter",
        source: "arXiv:0706.2694",
        url: "https://arxiv.org/abs/0706.2694",
    },
    Reference {
        family: 13,
        authors: "Chacko, Goh & Harnik",
        year: 2005,
        title: "The Twin Higgs: Natural Electroweak Breaking from Mirror Symmetry",
        source: "arXiv:hep-ph/0506256",
        url: "https://arxiv.org/abs/hep-ph/0506256",
    },
    Reference {
        family: 14,
        authors: "Strassler & Zurek",
        year: 2006,
        title: "Echoes of a Hidden Valley at Hadron Colliders",
        source: "arXiv:hep-ph/0604261",
        url: "https://arxiv.org/abs/hep-ph/0604261",
    },
    Reference {
        family: 15,
        authors: "Brandenberger & Peter",
        year: 2016,
        title: "Bouncing Cosmologies: Progress and Problems",
        source: "arXiv:1603.05834",
        url: "https://arxiv.org/abs/1603.05834",
    },
    Reference {
        family: 16,
        authors: "Hartle & Hawking",
        year: 1983,
        title: "Wave function of the Universe",
        source: "Phys. Rev. D 28, 2960",
        url: "https://doi.org/10.1103/PhysRevD.28.2960",
    },
    Reference {
        family: 16,
        authors: "Vilenkin",
        year: 1984,
        title: "Quantum creation of universes",
        source: "Phys. Rev. D 30, 509",
        url: "https://doi.org/10.1103/PhysRevD.30.509",
    },
    Reference {
        family: 17,
        authors: "Ashtekar, Pawlowski & Singh",
        year: 2006,
        title: "Quantum Nature of the Big Bang",
        source: "arXiv:gr-qc/0602086",
        url: "https://arxiv.org/abs/gr-qc/0602086",
    },
    Reference {
        family: 18,
        authors: "Ambjørn, Barkley, Budd & Loll",
        year: 2011,
        title: "Baby Universes Revisited",
        source: "arXiv:1110.3998",
        url: "https://arxiv.org/abs/1110.3998",
    },
    Reference {
        family: 18,
        authors: "Smolin",
        year: 2006,
        title: "The status of cosmological natural selection",
        source: "arXiv:hep-th/0612185",
        url: "https://arxiv.org/abs/hep-th/0612185",
    },
    Reference {
        family: 19,
        authors: "Zurek",
        year: 2003,
        title: "Decoherence, einselection, and the quantum origins of the classical",
        source: "Rev. Mod. Phys. 75, 715",
        url: "https://arxiv.org/abs/quant-ph/0105127",
    },
    Reference {
        family: 20,
        authors: "DeWolfe, Freedman, Gubser & Karch",
        year: 1999,
        title: "Modeling the fifth dimension with scalars and gravity",
        source: "arXiv:hep-th/9909134",
        url: "https://arxiv.org/abs/hep-th/9909134",
    },
    Reference {
        family: 21,
        authors: "Marsh",
        year: 2015,
        title: "Axion Cosmology",
        source: "arXiv:1510.07633",
        url: "https://arxiv.org/abs/1510.07633",
    },
    Reference {
        family: 22,
        authors: "Coleman",
        year: 1977,
        title: "Fate of the false vacuum: Semiclassical theory",
        source: "Phys. Rev. D 15, 2929",
        url: "https://doi.org/10.1103/PhysRevD.15.2929",
    },
    Reference {
        family: 22,
        authors: "Degrassi et al.",
        year: 2012,
        title: "Higgs mass and vacuum stability in the Standard Model at NNLO",
        source: "arXiv:1205.6497",
        url: "https://arxiv.org/abs/1205.6497",
    },
    Reference {
        family: 23,
        authors: "Weinberg",
        year: 1987,
        title: "Anthropic Bound on the Cosmological Constant",
        source: "Phys. Rev. Lett. 59, 2607",
        url: "https://doi.org/10.1103/PhysRevLett.59.2607",
    },
    Reference {
        family: 23,
        authors: "Gibbons & Turok",
        year: 2006,
        title: "The Measure Problem in Cosmology",
        source: "arXiv:hep-th/0609095",
        url: "https://arxiv.org/abs/hep-th/0609095",
    },
    Reference {
        family: 24,
        authors: "Brax, van de Bruck & Davis",
        year: 2004,
        title: "Brane World Cosmology",
        source: "arXiv:hep-th/0404011",
        url: "https://arxiv.org/abs/hep-th/0404011",
    },
    Reference {
        family: GENERAL,
        authors: "Tegmark",
        year: 2003,
        title: "Parallel Universes",
        source: "arXiv:astro-ph/0302131",
        url: "https://arxiv.org/abs/astro-ph/0302131",
    },
];
