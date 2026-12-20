//! The screened-5D transfer identifiability experiment.
//!
//! The parent repository models two branes coupled through a screened fifth
//! dimension. In transverse Fourier space the transfer is
//!
//! ```text
//! T(k; m, z) = exp(-sqrt(k^2 + m^2) * z)
//! ```
//!
//! with `m` the warp/screening mass and `z` the brane separation. The
//! scientific question here is not whether the formula is pretty: it is
//! **identifiability**. `m` and `z` enter only through the product
//! `sqrt(k^2 + m^2) * z`, so a finite range of `k` with noise leaves a
//! banana-shaped degeneracy. This module quantifies it with a grid
//! likelihood, a profile interval, the Fisher information matrix, a
//! distribution-free permutation test against a flat (no k-dependence) null,
//! and injection-recovery power.
//!
//! Real data format: comma/tab/space separated `k, ratio, sigma` per line
//! (`#` comments allowed). A measured force or potential ratio between two
//! branes at wavenumber `k`, with its uncertainty, plugs straight in.

use crate::rng::Rng;
use crate::stats::{Summary, summarize};

/// Fourier modes sampled by the synthetic benchmark.
pub const K_SAMPLES: [f64; 8] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0];

/// After the coarse scan over the box, zoom in with this many rounds...
pub const REFINE_ROUNDS: usize = 3;
/// ...each a (REFINE_STEPS+1) x (REFINE_STEPS+1) local scan.
pub const REFINE_STEPS: usize = 21;
/// Resolution of the 1D profile scans.
pub const PROFILE_STEPS: usize = 401;

/// The screened transfer.
pub fn model(k: f64, m: f64, z: f64) -> f64 {
    (-((k * k + m * m).sqrt()) * z).exp()
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub k: f64,
    pub y: f64,
    pub sigma: f64,
}

#[derive(Clone, Debug)]
pub struct Dataset {
    pub points: Vec<Point>,
}

impl Dataset {
    /// Noisy synthetic ratios around a known benchmark truth.
    pub fn synthetic(truth_m: f64, truth_z: f64, noise: f64, seed: u64) -> Self {
        assert!(noise > 0.0 && noise < 1.0);
        let mut rng = Rng::new(seed);
        let points = K_SAMPLES
            .iter()
            .map(|&k| {
                let mu = model(k, truth_m, truth_z);
                let sigma = (noise * mu).max(1e-9);
                Point {
                    k,
                    y: mu + rng.normal() * sigma,
                    sigma,
                }
            })
            .collect();
        Self { points }
    }

    /// Parse `k, ratio, sigma` records. Rejects non-finite or non-positive
    /// values and datasets too small to constrain two parameters.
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
            if fields.len() != 3 {
                return Err(format!(
                    "line {}: expected 'k, ratio, sigma', got {} field(s)",
                    lineno + 1,
                    fields.len()
                ));
            }
            let parse = |name: &str, s: &str| -> Result<f64, String> {
                s.parse::<f64>()
                    .map_err(|_| format!("line {}: {name} is not a number: '{s}'", lineno + 1))
                    .and_then(|v| {
                        if v.is_finite() && v > 0.0 {
                            Ok(v)
                        } else {
                            Err(format!(
                                "line {}: {name} must be finite and > 0",
                                lineno + 1
                            ))
                        }
                    })
            };
            points.push(Point {
                k: parse("k", fields[0])?,
                y: parse("ratio", fields[1])?,
                sigma: parse("sigma", fields[2])?,
            });
        }
        if points.len() < 3 {
            return Err(format!("need at least 3 data points, got {}", points.len()));
        }
        Ok(Self { points })
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// `sum ((y - T(k)) / sigma)^2`.
    pub fn chi2(&self, m: f64, z: f64) -> f64 {
        chi2_slice(&self.points, m, z)
    }

    /// Chi-square of the flat null model `T = 1`.
    pub fn flat_chi2(&self) -> f64 {
        flat_chi2_slice(&self.points)
    }

    /// Fingerprint of the exact `(k, y, sigma)` bit patterns, for the
    /// pre-registration block. Deterministic, not cryptographic.
    pub fn fingerprint(&self) -> u64 {
        let mut bytes = Vec::with_capacity(self.points.len() * 24);
        for p in &self.points {
            bytes.extend_from_slice(&p.k.to_bits().to_le_bytes());
            bytes.extend_from_slice(&p.y.to_bits().to_le_bytes());
            bytes.extend_from_slice(&p.sigma.to_bits().to_le_bytes());
        }
        pu_core::score::fnv1a(&bytes, pu_core::score::FNV_OFFSET)
    }
}

fn chi2_slice(points: &[Point], m: f64, z: f64) -> f64 {
    points
        .iter()
        .map(|p| {
            let r = (p.y - model(p.k, m, z)) / p.sigma;
            r * r
        })
        .sum()
}

fn flat_chi2_slice(points: &[Point]) -> f64 {
    points
        .iter()
        .map(|p| {
            let r = (p.y - 1.0) / p.sigma;
            r * r
        })
        .sum()
}

/// Rectangular parameter grid.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub m_min: f64,
    pub m_max: f64,
    pub m_steps: usize,
    pub z_min: f64,
    pub z_max: f64,
    pub z_steps: usize,
}

impl Grid {
    pub fn default_grid() -> Self {
        Self {
            m_min: 0.5,
            m_max: 8.0,
            m_steps: 81,
            z_min: 0.05,
            z_max: 1.0,
            z_steps: 81,
        }
    }

    pub fn coarse() -> Self {
        Self {
            m_min: 0.5,
            m_max: 8.0,
            m_steps: 21,
            z_min: 0.05,
            z_max: 1.0,
            z_steps: 21,
        }
    }

    pub fn m_at(&self, i: usize) -> f64 {
        if self.m_steps <= 1 {
            self.m_min
        } else {
            self.m_min + (self.m_max - self.m_min) * i as f64 / (self.m_steps - 1) as f64
        }
    }

    pub fn z_at(&self, j: usize) -> f64 {
        if self.z_steps <= 1 {
            self.z_min
        } else {
            self.z_min + (self.z_max - self.z_min) * j as f64 / (self.z_steps - 1) as f64
        }
    }

    pub fn cells(&self) -> usize {
        self.m_steps * self.z_steps
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fit {
    pub m: f64,
    pub z: f64,
    pub chi2: f64,
}

/// Brute-force maximum-likelihood fit on the grid. Deterministic: ties keep
/// the first `(m, z)` in scan order.
pub fn fit(data: &Dataset, grid: &Grid) -> Fit {
    fit_slice(&data.points, grid)
}

fn fit_slice(points: &[Point], grid: &Grid) -> Fit {
    let mut best = Fit {
        m: grid.m_min,
        z: grid.z_min,
        chi2: f64::INFINITY,
    };
    for i in 0..grid.m_steps {
        let m = grid.m_at(i);
        for j in 0..grid.z_steps {
            let z = grid.z_at(j);
            let chi2 = chi2_slice(points, m, z);
            if chi2 < best.chi2 {
                best = Fit { m, z, chi2 };
            }
        }
    }

    // Local zoom: the coarse box sets the prior range, refinement gives the
    // resolution the profile and injection tests need.
    let mut m_half = if grid.m_steps > 1 {
        (grid.m_max - grid.m_min) / (grid.m_steps - 1) as f64
    } else {
        (grid.m_max - grid.m_min) / 2.0
    };
    let mut z_half = if grid.z_steps > 1 {
        (grid.z_max - grid.z_min) / (grid.z_steps - 1) as f64
    } else {
        (grid.z_max - grid.z_min) / 2.0
    };
    for _ in 0..REFINE_ROUNDS {
        let m_lo = (best.m - m_half).max(grid.m_min);
        let m_hi = (best.m + m_half).min(grid.m_max);
        let z_lo = (best.z - z_half).max(grid.z_min);
        let z_hi = (best.z + z_half).min(grid.z_max);
        let mut refined = best;
        for i in 0..=REFINE_STEPS {
            let m = m_lo + (m_hi - m_lo) * i as f64 / REFINE_STEPS as f64;
            for j in 0..=REFINE_STEPS {
                let z = z_lo + (z_hi - z_lo) * j as f64 / REFINE_STEPS as f64;
                let chi2 = chi2_slice(points, m, z);
                if chi2 < refined.chi2 {
                    refined = Fit { m, z, chi2 };
                }
            }
        }
        best = refined;
        m_half = ((m_hi - m_lo) / REFINE_STEPS as f64).max(1e-12);
        z_half = ((z_hi - z_lo) / REFINE_STEPS as f64).max(1e-12);
    }
    best
}

/// Best `x` on `[min, max]`: coarse scan over `steps`, then local refinement.
fn minimize<F: Fn(f64) -> f64>(min: f64, max: f64, steps: usize, f: F) -> (f64, f64) {
    let mut best = (f64::INFINITY, min);
    for i in 0..steps {
        let x = min + (max - min) * i as f64 / (steps.max(2) - 1) as f64;
        let v = f(x);
        if v < best.0 {
            best = (v, x);
        }
    }
    let half = (max - min) / (steps.max(2) - 1) as f64;
    let lo = (best.1 - half).max(min);
    let hi = (best.1 + half).min(max);
    for i in 0..=200 {
        let x = lo + (hi - lo) * i as f64 / 200.0;
        let v = f(x);
        if v < best.0 {
            best = (v, x);
        }
    }
    best
}

/// Best `(chi2, z)` with `m` held fixed.
fn fit_z_fixed(points: &[Point], m: f64, grid: &Grid) -> (f64, f64) {
    minimize(grid.z_min, grid.z_max, grid.z_steps, |z| {
        chi2_slice(points, m, z)
    })
}

/// Best `(chi2, m)` with `z` held fixed.
fn fit_m_fixed(points: &[Point], z: f64, grid: &Grid) -> (f64, f64) {
    minimize(grid.m_min, grid.m_max, grid.m_steps, |m| {
        chi2_slice(points, m, z)
    })
}

/// Profile 68% interval (Delta chi-square = 1 for one parameter) and whether
/// each interval is bounded by the grid rather than by the data.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Profile {
    pub m: (f64, f64),
    pub z: (f64, f64),
    pub m_bounded: bool,
    pub z_bounded: bool,
}

pub fn profile(data: &Dataset, grid: &Grid, best: &Fit) -> Profile {
    let threshold = best.chi2 + 1.0;
    let (mut m_lo, mut m_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut z_lo, mut z_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    // Proper 1D profile likelihood: at each value of one parameter,
    // minimize over the other. The coarse fit grid cannot resolve a
    // Delta chi-square = 1 interval on its own.
    for i in 0..PROFILE_STEPS {
        let m = grid.m_min + (grid.m_max - grid.m_min) * i as f64 / (PROFILE_STEPS - 1) as f64;
        if fit_z_fixed(&data.points, m, grid).0 <= threshold {
            m_lo = m_lo.min(m);
            m_hi = m_hi.max(m);
        }
    }
    for j in 0..PROFILE_STEPS {
        let z = grid.z_min + (grid.z_max - grid.z_min) * j as f64 / (PROFILE_STEPS - 1) as f64;
        if fit_m_fixed(&data.points, z, grid).0 <= threshold {
            z_lo = z_lo.min(z);
            z_hi = z_hi.max(z);
        }
    }
    if !m_lo.is_finite() || !z_lo.is_finite() {
        return Profile {
            m: (best.m, best.m),
            z: (best.z, best.z),
            m_bounded: false,
            z_bounded: false,
        };
    }
    Profile {
        m: (m_lo, m_hi),
        z: (z_lo, z_hi),
        m_bounded: m_lo > grid.m_min + 1e-9 && m_hi < grid.m_max - 1e-9,
        z_bounded: z_lo > grid.z_min + 1e-9 && z_hi < grid.z_max - 1e-9,
    }
}

/// Gaussian Fisher information at a point: marginal errors, correlation and
/// the condition number of the 2x2 matrix.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fisher {
    pub sigma_m: f64,
    pub sigma_z: f64,
    pub correlation: f64,
    pub condition: f64,
}

pub fn fisher(data: &Dataset, m: f64, z: f64) -> Fisher {
    let (mut a, mut b, mut c) = (0.0f64, 0.0f64, 0.0f64);
    for p in &data.points {
        let kappa = (p.k * p.k + m * m).sqrt();
        let mu = model(p.k, m, z);
        let dm = -z * m / kappa * mu;
        let dz = -kappa * mu;
        let w = 1.0 / (p.sigma * p.sigma);
        a += w * dm * dm;
        b += w * dm * dz;
        c += w * dz * dz;
    }
    let det = a * c - b * b;
    if det <= 0.0 || a <= 0.0 || c <= 0.0 {
        return Fisher {
            sigma_m: f64::INFINITY,
            sigma_z: f64::INFINITY,
            correlation: f64::NAN,
            condition: f64::INFINITY,
        };
    }
    let disc = ((a - c) * (a - c) + 4.0 * b * b).sqrt();
    let l_max = 0.5 * (a + c + disc);
    let l_min = 0.5 * (a + c - disc);
    Fisher {
        sigma_m: (c / det).sqrt(),
        sigma_z: (a / det).sqrt(),
        correlation: -b / (a * c).sqrt(),
        condition: l_max / l_min,
    }
}

/// Permutation test of the transfer model against a flat null.
#[derive(Clone, Debug)]
pub struct Permutation {
    pub observed: f64,
    pub p: f64,
    pub null: Vec<f64>,
}

/// Shuffle the flat-model residuals across `k`, refit, and count how often
/// the shuffled improvement matches the observed one. No distributional
/// assumption is made.
pub fn permutation_test(
    data: &Dataset,
    grid: &Grid,
    permutations: usize,
    seed: u64,
) -> Permutation {
    let best = fit(data, grid);
    let observed = data.flat_chi2() - best.chi2;
    let residuals: Vec<f64> = data.points.iter().map(|p| p.y - 1.0).collect();
    let mut rng = Rng::new(seed);
    let mut buffer: Vec<Point> = data.points.clone();
    let mut permuted = residuals.clone();
    let mut null = Vec::with_capacity(permutations);
    for _ in 0..permutations {
        rng.shuffle(&mut permuted);
        for (slot, &r) in buffer.iter_mut().zip(&permuted) {
            slot.y = 1.0 + r;
        }
        let shuffled_best = fit_slice(&buffer, grid);
        let shuffled_flat = flat_chi2_slice(&buffer);
        null.push(shuffled_flat - shuffled_best.chi2);
    }
    Permutation {
        observed,
        p: crate::stats::permutation_p(observed, &null),
        null,
    }
}

/// Injection-recovery power: fit z freely and with m fixed at the benchmark,
/// over independent noisy datasets.
#[derive(Clone, Copy, Debug)]
pub struct Recovery {
    pub truth: (f64, f64),
    pub free_z: Summary,
    pub fixed_z: Summary,
    pub free_m: Summary,
    pub failures: usize,
}

pub fn injection_recovery(
    truth_m: f64,
    truth_z: f64,
    noise: f64,
    seed: u64,
    grid: &Grid,
    injections: usize,
) -> Recovery {
    assert!(injections > 0);
    let mut free_z = Vec::with_capacity(injections);
    let mut fixed_z = Vec::with_capacity(injections);
    let mut free_m = Vec::with_capacity(injections);
    let mut failures = 0;
    for s in 0..injections {
        let ds = Dataset::synthetic(truth_m, truth_z, noise, seed.wrapping_add(s as u64));
        let best = fit(&ds, grid);
        if !best.chi2.is_finite() {
            failures += 1;
            continue;
        }
        free_z.push(best.z);
        free_m.push(best.m);
        fixed_z.push(fit_z_fixed(&ds.points, truth_m, grid).1);
    }
    if free_z.is_empty() {
        free_z.push(f64::NAN);
        free_m.push(f64::NAN);
        fixed_z.push(f64::NAN);
    }
    Recovery {
        truth: (truth_m, truth_z),
        free_z: summarize(free_z),
        fixed_z: summarize(fixed_z),
        free_m: summarize(free_m),
        failures,
    }
}

/// Render a 2D profile-likelihood figure (`m` horizontal, `z` vertical) with
/// Delta chi-square bands at 1, 4 and 9, plus the best-fit cross.
pub fn contour_svg(data: &Dataset, grid: &Grid, best: &Fit, width: u32, height: u32) -> String {
    use core::fmt::Write as _;

    let w = width as f64;
    let h = height as f64;
    let (pl, pr, pt, pb) = (64.0, 24.0, 30.0, 54.0);
    let pw = w - pl - pr;
    let ph = h - pt - pb;
    let sx = |m: f64| pl + (m - grid.m_min) / (grid.m_max - grid.m_min) * pw;
    let sy = |z: f64| pt + (1.0 - (z - grid.z_min) / (grid.z_max - grid.z_min)) * ph;

    let mut out = String::with_capacity(24_000);
    writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" width=\"{width}\" height=\"{height}\" role=\"img\" aria-label=\"Profile likelihood for screening mass and brane separation\">"
    )
    .expect("String write");
    writeln!(
        out,
        "<rect width=\"100%\" height=\"100%\" fill=\"#f7f6f3\"/>"
    )
    .expect("String write");
    writeln!(
        out,
        "<rect x=\"{pl}\" y=\"{pt}\" width=\"{pw}\" height=\"{ph}\" fill=\"#fffefb\" stroke=\"#d5d1c8\"/>"
    )
    .expect("String write");

    // Outer band first, darkest last.
    for (limit, floor, color) in [
        (9.0, 4.0, "#dedbd2"),
        (4.0, 1.0, "#a8a399"),
        (1.0, -1.0, "#2f5d4f"),
    ] {
        let n = 121;
        for i in 0..n {
            let m = grid.m_min + (grid.m_max - grid.m_min) * i as f64 / (n - 1) as f64;
            for j in 0..n {
                let z = grid.z_min + (grid.z_max - grid.z_min) * j as f64 / (n - 1) as f64;
                let d = data.chi2(m, z) - best.chi2;
                if d <= limit && d > floor {
                    writeln!(
                        out,
                        "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"2.4\" fill=\"{color}\" fill-opacity=\"0.55\"/>",
                        sx(m),
                        sy(z)
                    )
                    .expect("String write");
                }
            }
        }
    }

    let bx = sx(best.m);
    let by = sy(best.z);
    writeln!(
        out,
        "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#9f2f2d\" stroke-width=\"1.2\"/><line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#9f2f2d\" stroke-width=\"1.2\"/>",
        bx - 6.0,
        by,
        bx + 6.0,
        by,
        bx,
        by - 6.0,
        bx,
        by + 6.0
    )
    .expect("String write");

    for t in 0..=4 {
        let frac = t as f64 / 4.0;
        let m = grid.m_min + (grid.m_max - grid.m_min) * frac;
        let x = sx(m);
        writeln!(
            out,
            "<line x1=\"{x:.1}\" y1=\"{:.1}\" x2=\"{x:.1}\" y2=\"{:.1}\" stroke=\"#d5d1c8\"/><text x=\"{x:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"Consolas, monospace\" font-size=\"10\" fill=\"#6f6b64\">{m:.2}</text>",
            pt + ph,
            pt + ph + 5.0,
            pt + ph + 18.0
        )
        .expect("String write");
        let z = grid.z_min + (grid.z_max - grid.z_min) * frac;
        let y = sy(z);
        writeln!(
            out,
            "<line x1=\"{:.1}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\" stroke=\"#d5d1c8\"/><text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-family=\"Consolas, monospace\" font-size=\"10\" fill=\"#6f6b64\">{z:.2}</text>",
            pl - 5.0,
            pl,
            pl - 8.0,
            y + 3.0
        )
        .expect("String write");
    }

    writeln!(
        out,
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"Consolas, monospace\" font-size=\"10.5\" fill=\"#171716\">screening mass m</text>",
        pl + pw / 2.0,
        h - 16.0
    )
    .expect("String write");
    writeln!(
        out,
        "<text transform=\"translate(16 {:.1}) rotate(-90)\" text-anchor=\"middle\" font-family=\"Consolas, monospace\" font-size=\"10.5\" fill=\"#171716\">brane separation z</text>",
        pt + ph / 2.0
    )
    .expect("String write");
    writeln!(
        out,
        "<text x=\"{pl}\" y=\"{:.1}\" font-family=\"Consolas, monospace\" font-size=\"9.5\" fill=\"#6f6b64\">Delta chi2: 1 (dark) · 4 (mid) · 9 (pale)   cross: best fit</text>",
        pt - 10.0
    )
    .expect("String write");
    writeln!(out, "</svg>").expect("String write");
    out
}

/// Render the same profile-likelihood figure as a standalone TikZ snippet
/// for direct inclusion in the LaTeX manuscript.
pub fn contour_tikz(data: &Dataset, grid: &Grid, best: &Fit, width: u32, height: u32) -> String {
    use core::fmt::Write as _;

    let w = width as f64;
    let h = height as f64;
    let (pl, pr, pt, pb) = (64.0, 24.0, 30.0, 54.0);
    let pw = w - pl - pr;
    let ph = h - pt - pb;
    let sx = |m: f64| pl + (m - grid.m_min) / (grid.m_max - grid.m_min) * pw;
    let fy = |y: f64| h - y;
    let sy = |z: f64| fy(pt + (1.0 - (z - grid.z_min) / (grid.z_max - grid.z_min)) * ph);

    let mut out = String::with_capacity(28_000);
    out.push_str("\\begin{tikzpicture}[x=1pt,y=1pt,line cap=round]\n");
    for (name, rgb) in [
        ("pubg", "247,246,243"),
        ("pusurf", "255,254,251"),
        ("puink", "23,23,22"),
        ("pumuted", "111,107,100"),
        ("puline", "213,209,200"),
        ("pubandA", "47,93,79"),
        ("pubandB", "168,163,153"),
        ("pubandC", "222,219,210"),
        ("pucross", "159,47,45"),
    ] {
        writeln!(out, "\\definecolor{{{name}}}{{RGB}}{{{rgb}}}").expect("String write");
    }
    writeln!(out, r"\fill[pubg] (0,0) rectangle ({w},{h});").expect("String write");
    writeln!(
        out,
        r"\fill[pusurf] ({pl},{}) rectangle ({},{});",
        fy(pt + ph),
        pl + pw,
        fy(pt)
    )
    .expect("String write");
    writeln!(
        out,
        r"\draw[puline] ({pl},{}) rectangle ({},{});",
        fy(pt + ph),
        pl + pw,
        fy(pt)
    )
    .expect("String write");

    for (limit, floor, color) in [
        (9.0, 4.0, "pubandC"),
        (4.0, 1.0, "pubandB"),
        (1.0, -1.0, "pubandA"),
    ] {
        let n = 121;
        for i in 0..n {
            let m = grid.m_min + (grid.m_max - grid.m_min) * i as f64 / (n - 1) as f64;
            for j in 0..n {
                let z = grid.z_min + (grid.z_max - grid.z_min) * j as f64 / (n - 1) as f64;
                let d = data.chi2(m, z) - best.chi2;
                if d <= limit && d > floor {
                    writeln!(
                        out,
                        r"\fill[{color}] ({:.1},{:.1}) circle (2.4pt);",
                        sx(m),
                        sy(z)
                    )
                    .expect("String write");
                }
            }
        }
    }

    let bx = sx(best.m);
    let by = sy(best.z);
    writeln!(
        out,
        r"\draw[pucross,line width=1.2pt] ({:.1},{:.1}) -- ({:.1},{:.1});",
        bx - 6.0,
        by,
        bx + 6.0,
        by
    )
    .expect("String write");
    writeln!(
        out,
        r"\draw[pucross,line width=1.2pt] ({:.1},{:.1}) -- ({:.1},{:.1});",
        bx,
        by - 6.0,
        bx,
        by + 6.0
    )
    .expect("String write");

    for t in 0..=4 {
        let frac = t as f64 / 4.0;
        let m = grid.m_min + (grid.m_max - grid.m_min) * frac;
        let x = sx(m);
        writeln!(
            out,
            r"\draw[puline] ({x:.1},{}) -- ({x:.1},{});",
            fy(pt + ph),
            fy(pt + ph + 5.0)
        )
        .expect("String write");
        writeln!(
            out,
            r"\node[anchor=north,font=\scriptsize\ttfamily,text=pumuted] at ({x:.1},{}) {{{m:.2}}};",
            fy(pt + ph + 18.0)
        )
        .expect("String write");
        let z = grid.z_min + (grid.z_max - grid.z_min) * frac;
        let y = sy(z);
        writeln!(
            out,
            r"\draw[puline] ({},{y:.1}) -- ({},{y:.1});",
            pl - 5.0,
            pl
        )
        .expect("String write");
        writeln!(
            out,
            r"\node[anchor=east,font=\scriptsize\ttfamily,text=pumuted] at ({},{y:.1}) {{{z:.2}}};",
            pl - 8.0
        )
        .expect("String write");
    }

    writeln!(
        out,
        r"\node[anchor=north,font=\scriptsize\ttfamily,text=puink] at ({:.1},{:.1}) {{screening mass $m$}};",
        pl + pw / 2.0,
        fy(h - 16.0)
    )
    .expect("String write");
    writeln!(
        out,
        r"\node[rotate=90,anchor=south,font=\scriptsize\ttfamily,text=puink] at ({:.1},{:.1}) {{brane separation $z$}};",
        16.0,
        fy(pt + ph / 2.0)
    )
    .expect("String write");
    writeln!(
        out,
        r"\node[anchor=west,font=\tiny\ttfamily,text=pumuted] at ({pl},{}) {{Delta $\chi^2$: 1 (dark), 4 (mid), 9 (pale) \quad cross: best fit}};",
        fy(pt - 10.0)
    )
    .expect("String write");
    out.push_str("\\end{tikzpicture}\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transfer_limits_and_monotonicity() {
        assert!((model(0.0, 3.0, 0.3) - (-0.9f64).exp()).abs() < 1e-14);
        assert_eq!(model(1.0, 0.0, 0.0), 1.0);
        let mut last = 1.0;
        for k in [1.0, 2.0, 4.0, 8.0] {
            let t = model(k, 3.0, 0.3);
            assert!(t < last, "transfer must fall with k");
            assert!(t > 0.0);
            last = t;
        }
    }

    #[test]
    fn csv_roundtrip_and_rejection() {
        let ds = Dataset::parse_csv("# k, ratio, sigma\n1, 0.5, 0.01\n2\t0.3\t0.01\n3 0.2 0.01\n")
            .unwrap();
        assert_eq!(ds.len(), 3);
        assert!(Dataset::parse_csv("1, 0.5\n").is_err());
        assert!(Dataset::parse_csv("1, 0.5, -1\n2, 0.3, 0.1\n3, 0.2, 0.1\n").is_err());
        assert!(Dataset::parse_csv("1, 0.5, 0.1\n2, 0.3, 0.1\n").is_err());
    }

    #[test]
    fn low_noise_fit_recovers_the_truth() {
        let grid = Grid::default_grid();
        let truth = (3.0, 0.3);
        let ds = Dataset::synthetic(truth.0, truth.1, 1e-3, 11);
        let best = fit(&ds, &grid);
        assert!((best.m - truth.0).abs() < 0.02, "m={}", best.m);
        assert!((best.z - truth.1).abs() < 0.01, "z={}", best.z);
        assert!(best.chi2 < 50.0, "chi2={}", best.chi2);
    }

    #[test]
    fn likelihood_is_degenerate_along_m_z() {
        let grid = Grid::default_grid();
        let ds = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let best = fit(&ds, &grid);
        let prof = profile(&ds, &grid, &best);
        let fish = fisher(&ds, best.m, best.z);
        // The two parameters are strongly correlated and m is far less
        // identifiable than z: that is the m-z degeneracy, quantified.
        assert!(fish.condition > 100.0, "condition={}", fish.condition);
        assert!(fish.correlation.abs() > 0.5, "corr={}", fish.correlation);
        assert!(
            prof.m.1 - prof.m.0 > prof.z.1 - prof.z.0,
            "m profile {:?} should be wider than z profile {:?}",
            prof.m,
            prof.z
        );
    }

    #[test]
    fn permutation_detects_a_signal_and_not_a_flat_dataset() {
        let grid = Grid::coarse();
        let signal = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let strong = permutation_test(&signal, &grid, 100, 99);
        assert!(strong.p <= 0.05, "p={}", strong.p);

        // Null dataset: flat ratios with noise.
        let mut rng = Rng::new(5);
        let flat = Dataset {
            points: K_SAMPLES
                .iter()
                .map(|&k| Point {
                    k,
                    y: 1.0 + 0.02 * rng.normal(),
                    sigma: 0.02,
                })
                .collect(),
        };
        let weak = permutation_test(&flat, &grid, 100, 99);
        assert!(weak.p > 0.05, "p={}", weak.p);
    }

    #[test]
    fn injection_recovery_recovers_the_benchmark() {
        let grid = Grid::coarse();
        let rec = injection_recovery(3.0, 0.3, 0.02, 100, &grid, 8);
        assert_eq!(rec.failures, 0);
        assert!((rec.fixed_z.median - 0.3).abs() < 0.02, "{:?}", rec.fixed_z);
        assert!((rec.free_z.median - 0.3).abs() < 0.02, "{:?}", rec.free_z);
        assert!(rec.free_z.width68() < 0.05, "{:?}", rec.free_z);
        assert!((rec.free_m.median - 3.0).abs() < 0.5, "{:?}", rec.free_m);
    }

    #[test]
    fn low_k_transfer_depends_only_on_the_product_m_z() {
        // Exact at k = 0: T = exp(-m z), so (m, z) and (m', z') with the same
        // product are indistinguishable in the monopole.
        let a = model(0.0, 2.0, 0.6);
        let b = model(0.0, 4.0, 0.3);
        assert!((a - b).abs() < 1e-12, "{a} vs {b}");
        // At k > 0 the degeneracy is broken: the k-dependence differs.
        assert!((model(5.0, 2.0, 0.6) - model(5.0, 4.0, 0.3)).abs() > 1e-6);
    }

    #[test]
    fn csv_parser_survives_arbitrary_text() {
        use crate::rng::Rng;
        let alphabet = b"0123456789.,-+eE \t\n#abc_xyz";
        let mut rng = Rng::new(12345);
        for _ in 0..3000 {
            let len = (rng.next_u64() % 48) as usize;
            let text: String = (0..len)
                .map(|_| alphabet[(rng.next_u64() as usize) % alphabet.len()] as char)
                .collect();
            if let Ok(ds) = Dataset::parse_csv(&text) {
                assert!(ds.len() >= 3);
                for p in &ds.points {
                    assert!(p.k.is_finite() && p.k > 0.0);
                    assert!(p.y.is_finite());
                    assert!(p.sigma.is_finite() && p.sigma > 0.0);
                }
            }
        }
    }

    #[test]
    fn contour_figure_is_well_formed() {
        let grid = Grid::coarse();
        let ds = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let best = fit(&ds, &grid);
        let svg = contour_svg(&ds, &grid, &best, 480, 360);
        assert!(svg.starts_with("<svg"));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert!(svg.contains("screening mass m"));
        assert!(
            svg.contains("fill=\"#2f5d4f\""),
            "the 68% band should be drawn"
        );
        assert!(!svg.contains("NaN"));
    }

    #[test]
    fn contour_tikz_is_well_formed() {
        let grid = Grid::coarse();
        let ds = Dataset::synthetic(3.0, 0.3, 0.02, 7);
        let best = fit(&ds, &grid);
        let tikz = contour_tikz(&ds, &grid, &best, 480, 360);
        assert!(tikz.starts_with("\\begin{tikzpicture}"));
        assert!(tikz.trim_end().ends_with("\\end{tikzpicture}"));
        assert!(!tikz.contains("NaN"));
        assert_eq!(
            tikz.matches('{').count(),
            tikz.matches('}').count(),
            "unbalanced braces"
        );
        for line in tikz.lines() {
            let line = line.trim_end();
            if line.starts_with("\\draw") || line.starts_with("\\fill") {
                assert!(line.ends_with(';'), "TikZ path without a semicolon: {line}");
            }
        }
    }
}
