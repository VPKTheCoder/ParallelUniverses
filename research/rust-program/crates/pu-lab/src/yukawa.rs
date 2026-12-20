//! A secondary analysis of published short-range gravity data.
//!
//! Source: J. G. Lee, PhD dissertation (University of Washington, 2020),
//! Table 11.4, extracted from Zenodo record 24887689 (CC-BY-4.0). The table
//! gives, for 66 Yukawa ranges `lambda`, a signed amplitude `alpha_hat` and
//! its 1-sigma error `sigma_alpha` from the Fourier-Bessel test of the
//! gravitational inverse-square law.
//!
//! This is **not** a new experiment and **not** pre-registered: it is a null
//! test (`alpha = 0`) and a constant-amplitude fit of an already-published
//! table. `alpha` is signed, so this cannot reuse the transfer test's
//! dataset type, which requires positive ratios.

use core::fmt;

pub const BUNDLED_CSV: &str = include_str!("../data/lee2020_table11_4.csv");

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub lambda_um: f64,
    pub alpha: f64,
    pub sigma: f64,
}

#[derive(Clone, Debug)]
pub struct Dataset {
    pub points: Vec<Point>,
}

impl Dataset {
    /// `lambda_um, alpha_hat, sigma_alpha` per line; `#` comments and one
    /// header line are allowed.
    pub fn parse_csv(text: &str) -> Result<Self, String> {
        let mut points = Vec::new();
        for (lineno, raw) in text.lines().enumerate() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line
                .split([',', '\t', ' '])
                .filter(|s| !s.is_empty())
                .collect();
            if fields
                .first()
                .is_some_and(|f| f.eq_ignore_ascii_case("lambda_um"))
            {
                continue;
            }
            if fields.len() != 3 {
                return Err(format!(
                    "line {}: expected 'lambda_um, alpha, sigma', got {} field(s)",
                    lineno + 1,
                    fields.len()
                ));
            }
            let parse = |name: &str, s: &str| -> Result<f64, String> {
                s.parse::<f64>()
                    .map_err(|_| format!("line {}: {name} is not a number: '{s}'", lineno + 1))
                    .and_then(|v| {
                        if v.is_finite() {
                            Ok(v)
                        } else {
                            Err(format!("line {}: {name} must be finite", lineno + 1))
                        }
                    })
            };
            let lambda_um = parse("lambda_um", fields[0])?;
            let alpha = parse("alpha", fields[1])?;
            let sigma = parse("sigma", fields[2])?;
            if lambda_um <= 0.0 {
                return Err(format!("line {}: lambda_um must be > 0", lineno + 1));
            }
            if sigma <= 0.0 {
                return Err(format!("line {}: sigma must be > 0", lineno + 1));
            }
            points.push(Point {
                lambda_um,
                alpha,
                sigma,
            });
        }
        if points.len() < 3 {
            return Err(format!("need at least 3 points, got {}", points.len()));
        }
        Ok(Self { points })
    }

    /// The copyrighted-but-CC-BY table shipped in `data/`.
    pub fn bundled() -> Self {
        Self::parse_csv(BUNDLED_CSV).expect("bundled Lee 2020 table is valid")
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Report {
    pub n: usize,
    pub lambda_min_um: f64,
    pub lambda_max_um: f64,
    /// Chi-square of the null `alpha = 0`.
    pub chi2_null: f64,
    pub dof: usize,
    pub chi2_per_dof: f64,
    /// Inverse-variance weighted mean of the signed amplitude.
    pub weighted_mean: f64,
    pub weighted_sigma: f64,
    pub z: f64,
    /// One-sided 95% upper bound on a constant amplitude, mean + 1.645 sigma.
    pub upper95: f64,
    pub pulls_2sigma: usize,
    pub pulls_3sigma: usize,
}

pub fn analyze(ds: &Dataset) -> Report {
    let mut sum_w = 0.0;
    let mut sum_wx = 0.0;
    let mut chi2 = 0.0;
    let mut pulls_2sigma = 0;
    let mut pulls_3sigma = 0;
    let mut lambda_min_um = f64::INFINITY;
    let mut lambda_max_um = f64::NEG_INFINITY;
    for p in &ds.points {
        let w = 1.0 / (p.sigma * p.sigma);
        sum_w += w;
        sum_wx += w * p.alpha;
        let pull = (p.alpha / p.sigma).abs();
        chi2 += pull * pull;
        if pull > 2.0 {
            pulls_2sigma += 1;
        }
        if pull > 3.0 {
            pulls_3sigma += 1;
        }
        lambda_min_um = lambda_min_um.min(p.lambda_um);
        lambda_max_um = lambda_max_um.max(p.lambda_um);
    }
    let n = ds.points.len();
    let weighted_mean = sum_wx / sum_w;
    let weighted_sigma = (1.0 / sum_w).sqrt();
    Report {
        n,
        lambda_min_um,
        lambda_max_um,
        chi2_null: chi2,
        dof: n,
        chi2_per_dof: chi2 / n as f64,
        weighted_mean,
        weighted_sigma,
        z: weighted_mean / weighted_sigma,
        upper95: weighted_mean + 1.645 * weighted_sigma,
        pulls_2sigma,
        pulls_3sigma,
    }
}

impl fmt::Display for Report {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            f,
            "SHORT-RANGE GRAVITY NULL TEST (Lee 2020, PRL 124, 101101)"
        )?;
        writeln!(
            f,
            "----------------------------------------------------------------"
        )?;
        writeln!(
            f,
            "points             {}  (Yukawa range {:.1}-{:.1} um)",
            self.n, self.lambda_min_um, self.lambda_max_um
        )?;
        writeln!(
            f,
            "null chi2          {:.2}  (dof {}; chi2/dof {:.2})",
            self.chi2_null, self.dof, self.chi2_per_dof
        )?;
        writeln!(
            f,
            "weighted mean      alpha = {:+.3e} +/- {:.3e}  (z = {:+.2})",
            self.weighted_mean, self.weighted_sigma, self.z
        )?;
        writeln!(
            f,
            "95% upper bound    alpha < {:+.3e}  (one-sided, constant amplitude)",
            self.upper95
        )?;
        writeln!(
            f,
            "pulls              |pull| > 2: {}   |pull| > 3: {}",
            self.pulls_2sigma, self.pulls_3sigma
        )?;
        write!(
            f,
            "note               secondary, not pre-registered; z assumes independent errors"
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_comments_and_header() {
        let text = "# comment\nlambda_um,alpha_hat,sigma_alpha\n5, 10, 2\n6, 12, 3\n7, 8, 2\n";
        let ds = Dataset::parse_csv(text).unwrap();
        assert_eq!(ds.len(), 3);
        assert_eq!(
            ds.points[0],
            Point {
                lambda_um: 5.0,
                alpha: 10.0,
                sigma: 2.0
            }
        );
    }

    #[test]
    fn rejects_malformed() {
        assert!(Dataset::parse_csv("5, 10\n").is_err());
        assert!(Dataset::parse_csv("5, 10, 0\n6, 1, 1\n7, 1, 1\n").is_err());
        assert!(Dataset::parse_csv("-5, 10, 1\n6, 1, 1\n7, 1, 1\n").is_err());
        assert!(Dataset::parse_csv("5, 10, 1\n6, 1, 1\n").is_err());
    }

    #[test]
    fn weighted_mean_is_inverse_variance() {
        let text = "1, 1, 1\n2, 3, 1\n3, 5, 1\n";
        let report = analyze(&Dataset::parse_csv(text).unwrap());
        assert_eq!(report.n, 3);
        assert!((report.weighted_mean - 3.0).abs() < 1e-12);
        assert!((report.weighted_sigma - (1.0f64 / 3.0).sqrt()).abs() < 1e-12);
        assert!((report.chi2_null - 35.0).abs() < 1e-12);
        assert_eq!(report.pulls_2sigma, 2);
        assert_eq!(report.pulls_3sigma, 1);
    }

    #[test]
    fn csv_parser_survives_arbitrary_text() {
        use crate::rng::Rng;
        let alphabet = b"0123456789.,-+eE \t\n#abc_xyz";
        let mut rng = Rng::new(999);
        for _ in 0..3000 {
            let len = (rng.next_u64() % 48) as usize;
            let text: String = (0..len)
                .map(|_| alphabet[(rng.next_u64() as usize) % alphabet.len()] as char)
                .collect();
            if let Ok(ds) = Dataset::parse_csv(&text) {
                assert!(ds.len() >= 3);
                for p in &ds.points {
                    assert!(p.lambda_um.is_finite() && p.lambda_um > 0.0);
                    assert!(p.alpha.is_finite());
                    assert!(p.sigma.is_finite() && p.sigma > 0.0);
                }
            }
        }
    }

    #[test]
    fn bundled_table_is_the_published_one() {
        let ds = Dataset::bundled();
        assert_eq!(ds.len(), 66);
        let report = analyze(&ds);
        assert_eq!(report.n, 66);
        assert!(report.chi2_per_dof.is_finite());
        assert!(report.z.is_finite());
        assert!((report.lambda_min_um - 5.0).abs() < 1e-9);
        assert!((report.lambda_max_um - 8900.0).abs() < 1e-9);
    }
}
