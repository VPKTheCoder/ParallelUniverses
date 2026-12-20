//! Independent Rust reproduction of the homogeneous-sphere CSL force-noise
//! calculation from the CSL reproducibility benchmark v0.2
//! (Zenodo 24383179, CC-BY-4.0 text / MIT code; original sources: Zheng et
//! al., Phys. Rev. Research 2, 013057 (2020); Vinante et al.; Carlesso et
//! al.).
//!
//! For a homogeneous sphere of radius \(R\), density \(\rho\), in a CSL model
//! with collapse rate \(\lambda\) and correlation length \(r_C\), the
//! delta-correlated force PSD (two-sided convention) is
//!
//! \[
//!   S_{ff} = \frac{16\pi^2\hbar^2\lambda r_C^2\rho^2R^2}{3M_0^2}\,K(R/r_C),
//!   \qquad
//!   K(y) = 1-\frac{2}{y^2}+e^{-y^2}\left(1+\frac{2}{y^2}\right),
//! \]
//!
//! with \(M_0\) the CSL reference mass (1 amu). The one-sided convention
//! multiplies by 2. For small \(y\) the closed form cancels catastrophically,
//! so the series
//! \(K(y)=y^4/6-y^6/12+y^8/40-y^{10}/180+O(y^{12})\) is used below
//! \(y=0.05\).
//!
//! Only the sphere adapter is reproduced. The benchmark's cantilever and LISA
//! adapters require their own geometry quadrature and digitized traces and are
//! deliberately out of scope; the benchmark's own LISA table contains a
//! documented FAIL, so reproducing every anchor is not expected.

use core::fmt;

/// Reduced Planck constant, J s (CODATA, as used by the benchmark).
pub const HBAR: f64 = 1.054_571_817e-34;
/// CSL reference mass, kg (1 amu).
pub const M0: f64 = 1.660_539_066_60e-27;
/// The \(y=R/r_C\) below which the series branch is used.
pub const Y_SERIES_SWITCH: f64 = 0.05;

/// Benchmark sphere parameters.
pub const SPHERE_RADIUS_M: f64 = 1e-6;
pub const SPHERE_DENSITY_KG_M3: f64 = 1100.0;
/// Source two-sided amplitude spectral density, N/sqrt(Hz).
pub const SPHERE_SOURCE_ASD: f64 = 3.3e-20;
/// Relative tolerance of the source benchmark.
pub const BENCHMARK_TOLERANCE: f64 = 0.30;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Convention {
    /// \(32\pi^2/3\) prefactor (the benchmark's default).
    OneSided,
    /// \(16\pi^2/3\) prefactor, the delta-correlated strength used in the
    /// collapse-model literature.
    TwoSided,
}

impl Convention {
    pub const fn factor(self) -> f64 {
        match self {
            Self::OneSided => 2.0,
            Self::TwoSided => 1.0,
        }
    }
}

/// \(K(y)\) for a homogeneous sphere, with the stable series branch.
pub fn geometric_factor(radius: f64, r_c: f64) -> f64 {
    assert!(r_c > 0.0, "correlation length must be positive");
    let y = (radius / r_c).abs();
    if y < Y_SERIES_SWITCH {
        let y2 = y * y;
        let y4 = y2 * y2;
        y4 / 6.0 - y4 * y2 / 12.0 + y4 * y4 / 40.0 - y4 * y4 * y2 / 180.0
    } else {
        1.0 - 2.0 / (y * y) + (-y * y).exp() * (1.0 + 2.0 / (y * y))
    }
}

/// Mass of a homogeneous sphere, kg.
pub fn sphere_mass(radius: f64, density: f64) -> f64 {
    density * (4.0 / 3.0) * core::f64::consts::PI * radius.powi(3)
}

/// CSL force-noise PSD of a homogeneous sphere, N^2/Hz.
pub fn force_psd(lambda: f64, r_c: f64, radius: f64, density: f64, convention: Convention) -> f64 {
    let two_sided = 16.0
        * core::f64::consts::PI.powi(2)
        * HBAR.powi(2)
        * lambda
        * r_c.powi(2)
        * density.powi(2)
        * radius.powi(2)
        / (3.0 * M0.powi(2))
        * geometric_factor(radius, r_c);
    convention.factor() * two_sided
}

/// The \(\lambda\) at which the predicted PSD equals a measured force-noise
/// ceiling. Exact because \(S_{ff}\) is linear in \(\lambda\).
pub fn exclusion_lambda(
    r_c: f64,
    radius: f64,
    density: f64,
    ceiling: f64,
    convention: Convention,
) -> f64 {
    ceiling / force_psd(1.0, r_c, radius, density, convention)
}

/// Kinetic-energy growth rate along one axis, W.
pub fn heating_power(psd: f64, mass: f64, convention: Convention) -> f64 {
    psd / (2.0 * mass * convention.factor())
}

/// The CSL diffusion constant transcribed from Zheng et al. (2020), Eq. (3),
/// as an independent second implementation.
pub fn eta_zheng(lambda: f64, r_c: f64, radius: f64, mass: f64) -> f64 {
    let y2 = (radius / r_c).powi(2);
    let e = (-y2).exp();
    6.0 * r_c.powi(4) * lambda * mass.powi(2) / (M0.powi(2) * radius.powi(6))
        * (e - 1.0 + 0.5 * y2 * (e + 1.0))
}

/// Convert a diffusion constant to a force PSD (two-sided by definition).
pub fn force_psd_from_eta(eta: f64, convention: Convention) -> f64 {
    convention.factor() * HBAR.powi(2) * eta
}

/// One published sphere anchor: correlation length, the source's lambda, and
/// the benchmark's computed lambda (full precision from its results table).
#[derive(Clone, Copy, Debug)]
pub struct SphereAnchor {
    pub r_c: f64,
    pub source_lambda: f64,
    pub reference_lambda: f64,
}

/// The five sphere anchors shipped with the benchmark (Zenodo 24383179).
pub const SPHERE_ANCHORS: [SphereAnchor; 5] = [
    SphereAnchor {
        r_c: 1e-8,
        source_lambda: 4.198_459_643_620_190_4e-5,
        reference_lambda: 4.240_106_616_957_495_6e-5,
    },
    SphereAnchor {
        r_c: 1e-7,
        source_lambda: 3.981_071_705_534_969e-7,
        reference_lambda: 4.325_774_077_177_658_6e-7,
    },
    SphereAnchor {
        r_c: 3e-7,
        source_lambda: 5.830_624_163_108_403e-8,
        reference_lambda: 5.744_129_302_308_7e-8,
    },
    SphereAnchor {
        r_c: 1e-6,
        source_lambda: 3.981_071_705_534_969e-8,
        reference_lambda: 4.090_435_325_353_433e-8,
    },
    SphereAnchor {
        r_c: 1e-5,
        source_lambda: 2.506_001_486_541_291_7e-6,
        reference_lambda: 2.556_298_390_149_348e-6,
    },
];

#[derive(Clone, Copy, Debug)]
pub struct AnchorCheck {
    pub r_c: f64,
    pub source_lambda: f64,
    pub computed_lambda: f64,
    pub reference_lambda: f64,
    /// computed / source
    pub ratio_source: f64,
    /// computed / benchmark reference
    pub ratio_reference: f64,
    pub pass: bool,
}

/// Recompute the five sphere anchors with the benchmark's parameters and
/// one-sided convention.
pub fn check_sphere_anchors() -> Vec<AnchorCheck> {
    let ceiling = 2.0 * SPHERE_SOURCE_ASD.powi(2);
    SPHERE_ANCHORS
        .iter()
        .map(|a| {
            let computed = exclusion_lambda(
                a.r_c,
                SPHERE_RADIUS_M,
                SPHERE_DENSITY_KG_M3,
                ceiling,
                Convention::OneSided,
            );
            let ratio_source = computed / a.source_lambda;
            AnchorCheck {
                r_c: a.r_c,
                source_lambda: a.source_lambda,
                computed_lambda: computed,
                reference_lambda: a.reference_lambda,
                ratio_source,
                ratio_reference: computed / a.reference_lambda,
                pass: (ratio_source - 1.0).abs() <= BENCHMARK_TOLERANCE,
            }
        })
        .collect()
}

/// Table of the sphere anchors for the CLI.
pub struct AnchorReport {
    pub checks: Vec<AnchorCheck>,
}

impl AnchorReport {
    pub fn run() -> Self {
        Self {
            checks: check_sphere_anchors(),
        }
    }

    pub fn max_deviation_percent(&self) -> f64 {
        self.checks
            .iter()
            .map(|c| 100.0 * (c.ratio_source - 1.0).abs())
            .fold(0.0, f64::max)
    }

    pub fn all_pass(&self) -> bool {
        self.checks.iter().all(|c| c.pass)
    }
}

impl fmt::Display for AnchorReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "CSL FORCE-NOISE CROSS-CHECK (homogeneous sphere)")?;
        writeln!(
            f,
            "----------------------------------------------------------------"
        )?;
        writeln!(
            f,
            "{:<10} {:>13} {:>13} {:>9} {:>8} {:>6}",
            "rC (m)", "source lambda", "computed", "ratio", "dev %", "status"
        )?;
        for c in &self.checks {
            writeln!(
                f,
                "{:<10.0e} {:>13.5e} {:>13.5e} {:>9.4} {:>8.2} {:>6}",
                c.r_c,
                c.source_lambda,
                c.computed_lambda,
                c.ratio_source,
                100.0 * (c.ratio_source - 1.0).abs(),
                if c.pass { "PASS" } else { "FAIL" }
            )?;
        }
        writeln!(
            f,
            "tolerance  {:.0}% (from the source benchmark)",
            BENCHMARK_TOLERANCE * 100.0
        )?;
        writeln!(
            f,
            "reference  max |computed/reference - 1| is checked exactly by the unit tests"
        )?;
        write!(
            f,
            "note       independent Rust reproduction of the sphere adapter; no new bound claimed"
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_y_series_matches_the_limit_and_the_closed_form() {
        // K ~ y^4 / 6 for y -> 0.
        let k = geometric_factor(1e-2, 1.0);
        let limit = 1e-8 / 6.0;
        assert!((k / limit - 1.0).abs() < 1e-2, "k={k} limit={limit}");

        // Continuity at the switch: the closed form still has ~1e-8 relative
        // accuracy there, the series truncation is far smaller.
        let y = 0.049;
        let series = geometric_factor(y, 1.0);
        let closed = 1.0 - 2.0 / (y * y) + (-y * y).exp() * (1.0 + 2.0 / (y * y));
        assert!(
            (series - closed).abs() / closed < 1e-6,
            "series={series} closed={closed}"
        );
    }

    #[test]
    fn large_y_approaches_one_and_is_monotone() {
        let k = geometric_factor(1e3, 1.0);
        assert!(k > 0.999_99, "K(1e3)={k}");
        // K = 1 - 2/y^2 + O(e^{-y^2}), so the deficit times y^2 tends to 2.
        assert!(((1.0 - k) * 1e6 - 2.0).abs() < 1e-3);
        let mut last = 0.0;
        for i in 1..200 {
            let y = i as f64 * 0.05;
            let k = geometric_factor(y, 1.0);
            assert!(k >= last, "K must be non-decreasing: y={y}");
            last = k;
        }
    }

    #[test]
    fn psd_scalings_and_conventions() {
        let (r, rc, rho) = (1e-6, 1e-7, 1100.0);
        let base = force_psd(1.0, rc, r, rho, Convention::TwoSided);
        let doubled = force_psd(2.0, rc, r, rho, Convention::TwoSided);
        assert!((doubled / base - 2.0).abs() < 1e-12);
        let one_sided = force_psd(1.0, rc, r, rho, Convention::OneSided);
        assert!((one_sided / base - 2.0).abs() < 1e-12);
        let denser = force_psd(1.0, rc, r, 2.0 * rho, Convention::TwoSided);
        assert!((denser / base - 4.0).abs() < 1e-12);
    }

    #[test]
    fn eta_transcription_agrees_with_the_psd() {
        // y = R/rC = 1: both forms are numerically healthy.
        let (lambda, rc, r, rho) = (1e-16, 1e-6, 1e-6, 1100.0);
        let mass = sphere_mass(r, rho);
        let from_eta = force_psd_from_eta(eta_zheng(lambda, rc, r, mass), Convention::TwoSided);
        let direct = force_psd(lambda, rc, r, rho, Convention::TwoSided);
        assert!(
            (from_eta / direct - 1.0).abs() < 1e-10,
            "eta={from_eta} direct={direct}"
        );
    }

    #[test]
    fn published_sphere_anchors_reproduce_exactly() {
        let report = AnchorReport::run();
        assert_eq!(report.checks.len(), 5);
        assert!(
            report.all_pass(),
            "max dev {}%",
            report.max_deviation_percent()
        );
        for c in &report.checks {
            // The reference values come from the benchmark's own results
            // table; agreement should be at machine precision.
            assert!(
                (c.ratio_reference - 1.0).abs() < 1e-9,
                "rC={:e}: computed={:e} reference={:e}",
                c.r_c,
                c.computed_lambda,
                c.reference_lambda
            );
        }
    }
}
