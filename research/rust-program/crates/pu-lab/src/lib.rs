#![forbid(unsafe_code)]
//! `pu-lab`: a pre-registered, data-ready test for the screened-5D transfer.
//!
//! The workflow is deliberately Gate-5-shaped: freeze a pre-registration
//! block (model, grid, statistic, null, decision rule, power criterion and a
//! fingerprint of the exact data), then analyze. The block is committed to
//! with SHA-256, implemented in [`sha256`] from the FIPS 180-4 definition.
//! The data fingerprint inside the block is FNV-1a, a deterministic check
//! against accidental drift. A cryptographic commitment is still not a
//! trusted timestamp: that needs a separate party and custody, as the parent
//! repository's Gate 5 notes.
//!
//! Real data: `k, ratio, sigma` per line, where `ratio` is a measured
//! force/potential ratio between branes at wavenumber `k`. The benchmark
//! truth is used only to generate injections, never to fit file data.

pub mod csl;
pub mod rng;
pub mod sha256;
pub mod stats;
pub mod transfer;
pub mod yukawa;

use core::fmt;
use std::fmt::Write as _;

use transfer::{Dataset, Fisher, Fit, Grid, Permutation, Profile, Recovery};

#[derive(Clone, Debug)]
pub struct LabConfig {
    pub seed: u64,
    /// Relative Gaussian noise for synthetic data and injections.
    pub noise: f64,
    pub permutations: usize,
    pub injections: usize,
    pub grid: Grid,
    /// Benchmark parameters for synthetic data and injection-recovery.
    pub truth: (f64, f64),
    pub data: Option<Dataset>,
    pub data_label: String,
}

impl LabConfig {
    pub fn new() -> Self {
        Self {
            seed: 7,
            noise: 0.02,
            permutations: 500,
            injections: 20,
            grid: Grid::default_grid(),
            truth: (3.0, 0.3),
            data: None,
            data_label: "synthetic".into(),
        }
    }
}

impl Default for LabConfig {
    fn default() -> Self {
        Self::new()
    }
}

pub struct LabReport {
    pub config: LabConfig,
    pub data: Dataset,
    pub prereg: String,
    pub commitment: String,
    pub fit: Fit,
    pub permutation: Permutation,
    pub profile: Profile,
    pub fisher: Fisher,
    pub recovery: Recovery,
}

impl LabReport {
    pub fn dof(&self) -> usize {
        self.data.len().saturating_sub(2)
    }

    /// The pre-registered power criterion: the fixed-`m` z interval must be
    /// narrower than a quarter of the benchmark.
    pub fn power_adequate(&self) -> bool {
        self.recovery.fixed_z.width68() < 0.25 * self.config.truth.1
    }

    pub fn decision(&self) -> &'static str {
        if self.permutation.p < 0.01 {
            "screening signature detected (p < 0.01)"
        } else {
            "not detected (p >= 0.01)"
        }
    }
}

fn prereg_body(cfg: &LabConfig, data: &Dataset) -> String {
    let mut s = String::new();
    writeln!(s, "PARALLEL UNIVERSES - PRE-REGISTERED TRANSFER TEST").unwrap();
    writeln!(s, "=================================================").unwrap();
    writeln!(s, "Model              T(k) = exp(-sqrt(k^2 + m^2) z)").unwrap();
    writeln!(
        s,
        "Parameters         m: screening mass; z: brane separation"
    )
    .unwrap();
    let ks: Vec<String> = transfer::K_SAMPLES.iter().map(|k| format!("{k}")).collect();
    writeln!(s, "k samples          {}", ks.join(" ")).unwrap();
    writeln!(
        s,
        "Grid               m in [{}, {}] x {}; z in [{}, {}] x {}",
        cfg.grid.m_min,
        cfg.grid.m_max,
        cfg.grid.m_steps,
        cfg.grid.z_min,
        cfg.grid.z_max,
        cfg.grid.z_steps
    )
    .unwrap();
    if cfg.data.is_some() {
        writeln!(
            s,
            "Noise              per-point sigma from the file; injections use {:.1}% relative",
            cfg.noise * 100.0
        )
        .unwrap();
        writeln!(s, "Data               file '{}'", cfg.data_label).unwrap();
    } else {
        writeln!(
            s,
            "Noise              {:.1}% relative, Gaussian",
            cfg.noise * 100.0
        )
        .unwrap();
        writeln!(
            s,
            "Data               synthetic seed {} (benchmark m={}, z={})",
            cfg.seed, cfg.truth.0, cfg.truth.1
        )
        .unwrap();
    }
    writeln!(
        s,
        "Data fingerprint   FNV-1a 0x{:016x} over (k, y, sigma)",
        data.fingerprint()
    )
    .unwrap();
    writeln!(s, "H0                 flat ratio: no k-dependence (T = 1)").unwrap();
    writeln!(s, "H1                 screened 5D transfer").unwrap();
    writeln!(
        s,
        "Statistic          delta chi2 = chi2(flat) - chi2(best fit)"
    )
    .unwrap();
    writeln!(
        s,
        "Null               {} residual permutations, seed 0x{:016x}",
        cfg.permutations,
        cfg.seed ^ 0xA5A5_5A5A_A5A5_A5A5
    )
    .unwrap();
    writeln!(
        s,
        "Decision           p < 0.01 => screening signature detected"
    )
    .unwrap();
    writeln!(
        s,
        "Power criterion    fixed-m z 68% width < {:.2} * z_benchmark",
        0.25
    )
    .unwrap();
    writeln!(
        s,
        "Injections         {} datasets, seeds {}..{}",
        cfg.injections,
        cfg.seed.wrapping_add(1000),
        cfg.seed.wrapping_add(1000 + cfg.injections as u64 - 1)
    )
    .unwrap();
    writeln!(
        s,
        "Frozen             computed before the fit; does not depend on it"
    )
    .unwrap();
    writeln!(
        s,
        "Limits             SHA-256 commitment only; no trusted timestamp or data custody"
    )
    .unwrap();
    s
}

/// The pre-registration block and its SHA-256 commitment (over the block
/// above, excluding the commitment line itself).
pub fn prereg_text(cfg: &LabConfig, data: &Dataset) -> (String, String) {
    let body = prereg_body(cfg, data);
    let commitment = sha256::hex(&sha256::digest(body.as_bytes()));
    let text = format!("{body}Commitment         SHA-256 {commitment} over the block above\n");
    (text, commitment)
}

/// Freeze the pre-registration, then run the analysis.
pub fn run(cfg: &LabConfig) -> LabReport {
    let data = cfg
        .data
        .clone()
        .unwrap_or_else(|| Dataset::synthetic(cfg.truth.0, cfg.truth.1, cfg.noise, cfg.seed));
    let (prereg, commitment) = prereg_text(cfg, &data);
    let fit = transfer::fit(&data, &cfg.grid);
    let permutation = transfer::permutation_test(
        &data,
        &cfg.grid,
        cfg.permutations,
        cfg.seed ^ 0xA5A5_5A5A_A5A5_A5A5,
    );
    let profile = transfer::profile(&data, &cfg.grid, &fit);
    let fisher = transfer::fisher(&data, fit.m, fit.z);
    let recovery = transfer::injection_recovery(
        cfg.truth.0,
        cfg.truth.1,
        cfg.noise,
        cfg.seed.wrapping_add(1000),
        &cfg.grid,
        cfg.injections,
    );
    LabReport {
        config: cfg.clone(),
        data,
        prereg,
        commitment,
        fit,
        permutation,
        profile,
        fisher,
        recovery,
    }
}

impl fmt::Display for LabReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.prereg)?;
        writeln!(f, "\nANALYSIS")?;
        writeln!(f, "--------")?;
        writeln!(f, "points             {}", self.data.len())?;
        writeln!(
            f,
            "best fit           m = {:.6}  z = {:.6}",
            self.fit.m, self.fit.z
        )?;
        writeln!(
            f,
            "chi2               {:.6}  (dof {})",
            self.fit.chi2,
            self.dof()
        )?;
        writeln!(
            f,
            "delta chi2         {:.6}  (flat -> transfer)",
            self.permutation.observed
        )?;
        writeln!(
            f,
            "permutation p      {:.4}  ({} permutations)",
            self.permutation.p,
            self.permutation.null.len()
        )?;
        writeln!(
            f,
            "profile 68%        m [{:.4}, {:.4}] {}  z [{:.4}, {:.4}] {}",
            self.profile.m.0,
            self.profile.m.1,
            if self.profile.m_bounded {
                ""
            } else {
                "(grid-bounded)"
            },
            self.profile.z.0,
            self.profile.z.1,
            if self.profile.z_bounded {
                ""
            } else {
                "(grid-bounded)"
            }
        )?;
        writeln!(
            f,
            "Fisher             sigma_m = {:.4}  sigma_z = {:.4}  corr = {:.3}  cond = {:.1}",
            self.fisher.sigma_m,
            self.fisher.sigma_z,
            self.fisher.correlation,
            self.fisher.condition
        )?;
        writeln!(
            f,
            "injections ({}):   z free     median {:.4}  [{:.4}, {:.4}]  width {:.4}",
            self.config.injections,
            self.recovery.free_z.median,
            self.recovery.free_z.q16,
            self.recovery.free_z.q84,
            self.recovery.free_z.width68()
        )?;
        writeln!(
            f,
            "                   z fixed m  median {:.4}  [{:.4}, {:.4}]  width {:.4}",
            self.recovery.fixed_z.median,
            self.recovery.fixed_z.q16,
            self.recovery.fixed_z.q84,
            self.recovery.fixed_z.width68()
        )?;
        writeln!(
            f,
            "power              {}",
            if self.power_adequate() {
                "adequate for z at fixed m"
            } else {
                "UNDERPOWERED for z at fixed m"
            }
        )?;
        writeln!(f, "decision           {}", self.decision())?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn quick() -> LabConfig {
        LabConfig {
            permutations: 80,
            injections: 6,
            grid: Grid::coarse(),
            ..LabConfig::new()
        }
    }

    #[test]
    fn prereg_is_deterministic_and_data_sensitive() {
        let cfg = quick();
        let data = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let (a, ca) = prereg_text(&cfg, &data);
        let (b, cb) = prereg_text(&cfg, &data);
        assert_eq!(a, b);
        assert_eq!(ca, cb);
        assert_eq!(ca.len(), 64);
        assert!(ca.chars().all(|c| c.is_ascii_hexdigit()));
        let other = Dataset::synthetic(3.0, 0.3, 0.02, 8);
        let (c, cc) = prereg_text(&cfg, &other);
        assert_ne!(a, c);
        assert_ne!(ca, cc);
        assert!(a.contains("H0"));
        assert!(a.contains("Power criterion"));
    }

    #[test]
    fn prereg_does_not_depend_on_the_analysis() {
        // The block is a function of the plan and the data only; there is no
        // fitted value in it.
        let cfg = quick();
        let data = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let (text, _) = prereg_text(&cfg, &data);
        assert!(!text.contains("best fit           m"));
        assert!(!text.contains("permutation p      "));
        assert!(!text.contains("profile 68%"));
        assert!(!text.contains("Fisher             sigma_m"));
    }

    #[test]
    fn full_report_runs_and_is_reproducible() {
        let cfg = quick();
        let a = run(&cfg);
        let b = run(&cfg);
        assert_eq!(a.commitment, b.commitment);
        assert_eq!(a.fit, b.fit);
        assert_eq!(a.permutation.p, b.permutation.p);
        assert_eq!(a.profile, b.profile);
        assert_eq!(a.fisher, b.fisher);
        let text = format!("{a}");
        assert!(text.contains("PRE-REGISTERED TRANSFER TEST"));
        assert!(text.contains("ANALYSIS"));
        assert!(text.contains("decision"));
    }

    #[test]
    fn file_data_is_used_verbatim() {
        let text = "1, 0.50, 0.01\n2, 0.35, 0.01\n4, 0.18, 0.01\n6, 0.09, 0.01\n";
        let data = Dataset::parse_csv(text).unwrap();
        let cfg = LabConfig {
            data: Some(data.clone()),
            data_label: "test.csv".into(),
            permutations: 20,
            injections: 2,
            grid: Grid::coarse(),
            ..LabConfig::new()
        };
        let report = run(&cfg);
        assert_eq!(report.data.len(), 4);
        assert!(report.prereg.contains("file 'test.csv'"));
        assert!(report.prereg.contains("per-point sigma"));
    }
}
