//! One 3D scene template per family, parameterized by variant and probe.
//!
//! These are schematic illustrations of what each hypothesis is about, not
//! numerical solutions. Shared visual grammar:
//! - parallel grids are branes or sector layers;
//! - wire spheres are bubbles, sectors or horizons;
//! - trees are branch structure in the quantum-foundations families;
//! - surfaces are potentials or bounces.
//!
//! The probe channel adds a distinct overlay: mode rings (gravitational),
//! expansion arrows (cosmological), an interference trace (quantum),
//! particle tracks (particle), or a detector ring (tabletop).

use pu_core::theory::Theory;

use crate::scene::{HALF, Scene, TURN, V3, family_color, hash_signed, hash01, probe_color};

pub fn scene_for(t: &Theory) -> Scene {
    let v = t.variant as f32;
    let seed = t.id as u64;
    let base = family_color(t.family);
    let accent = probe_color(t.probe, base);
    let mut s = Scene::new();
    s.title = format!("{t}");
    s.caption = format!(
        "#{:04} {} / variant {} / {}",
        t.id,
        t.family_spec().name,
        t.variant,
        t.channel()
    );

    match t.family {
        // 0 RS1: two warped branes, hierarchy from geometry.
        0 => {
            let h = 0.45 + 0.05 * v;
            let warp = (-(1.1 + 0.12 * v) * h).exp().max(0.35);
            s.brane(-h, 2.1, 10, base, 0.5);
            s.brane(h, 2.1 * warp, 10, base, 0.5);
            for i in 0..9 {
                let x = -1.8 + 3.6 * i as f32 / 8.0;
                s.line(
                    V3::new(x, -h, 0.0),
                    V3::new(x * warp, h, 0.0),
                    0.6,
                    accent,
                    0.25 + 0.45 * warp,
                );
            }
            s.sphere(V3::new(0.0, h, 0.0), 0.16, 14, accent, 0.6);
        }
        // 1 RS2: one brane, graviton continuum above it.
        1 => {
            let h = 0.15 + 0.04 * v;
            s.brane(-h, 2.2, 11, base, 0.55);
            for i in 0..6 {
                s.ring_y(
                    V3::new(0.0, 0.25 + 0.26 * i as f32, 0.0),
                    0.5 + 0.22 * i as f32,
                    26,
                    base,
                    0.45 - 0.05 * i as f32,
                );
            }
            s.scatter(V3::new(0.0, 1.2, 0.0), 0.9, 30, seed, accent, 0.5);
        }
        // 2 DGP: brane with an induced-gravity halo and a crossover scale.
        2 => {
            let rc = 0.6 + 0.14 * v;
            s.brane(0.0, 2.2, 11, base, 0.55);
            for i in 0..5 {
                s.ring_y(
                    V3::ZERO,
                    rc * (0.45 + 0.32 * i as f32),
                    30,
                    accent,
                    0.45 - 0.06 * i as f32,
                );
            }
            for k in 0..14 {
                let a = TURN * k as f32 / 14.0;
                s.line(
                    V3::ZERO,
                    V3::new(rc * 2.0 * a.cos(), 0.0, rc * 2.0 * a.sin()),
                    0.45,
                    base,
                    0.28,
                );
            }
        }
        // 3 Ekpyrotic: two branes approaching, collision rings.
        3 => {
            let gap = 0.22 + 0.08 * v;
            s.brane(-gap, 2.0, 9, base, 0.5);
            s.brane(gap, 2.0, 9, base, 0.5);
            for i in 0..4 {
                s.ring_y(
                    V3::ZERO,
                    0.35 + 0.3 * i as f32,
                    28,
                    accent,
                    0.5 - 0.09 * i as f32,
                );
            }
            for k in 0..10 {
                let a = TURN * k as f32 / 10.0;
                let d = V3::new(a.cos(), 0.0, a.sin());
                for &y in &[-gap, gap] {
                    s.arrow(
                        d.scale(gap * 1.7).add(V3::new(0.0, y, 0.0)),
                        d.scale(gap * 0.9).add(V3::new(0.0, y, 0.0)),
                        base,
                        0.4,
                    );
                }
            }
        }
        // 4 Everett: branching tree of decohered worlds.
        4 => {
            let depth = 3 + t.variant % 3;
            s.tree(
                V3::new(0.0, -1.2, 0.0),
                V3::new(0.0, 1.0, 0.0),
                0.85,
                depth,
                2,
                0.65,
                seed,
                base,
                0.85,
            );
            s.scatter(V3::new(0.0, 0.4, 0.0), 1.2, 24, seed ^ 0x51, accent, 0.35);
        }
        // 5 Bohm: branch structure with guided trajectories.
        5 => {
            s.tree(
                V3::new(0.0, -1.2, 0.0),
                V3::new(0.0, 1.0, 0.0),
                0.8,
                4,
                2,
                0.6,
                seed,
                base,
                0.55,
            );
            for i in 0..5 {
                let mut p = V3::new(hash_signed(seed, i) * 0.2, -1.2, 0.0);
                let mut pts = vec![p];
                for j in 0..14 {
                    p = p.add(V3::new(
                        (j as f32 * 0.4 + i as f32).sin() * 0.09,
                        0.16,
                        (j as f32 * 0.31).cos() * 0.06,
                    ));
                    pts.push(p);
                }
                s.polyline(&pts, 0.8, accent, 0.65);
            }
        }
        // 6 GRW: many branches, one collapsing into a localized blob.
        6 => {
            s.tree(
                V3::new(0.0, -1.2, 0.0),
                V3::new(0.0, 1.0, 0.0),
                0.8,
                4,
                2,
                0.6,
                seed,
                base,
                0.22,
            );
            let mut p = V3::new(0.0, -1.2, 0.0);
            let mut pts = vec![p];
            for j in 0..10 {
                p = p.add(V3::new(0.05 * (j as f32).sin(), 0.18, 0.03 * j as f32));
                pts.push(p);
            }
            s.polyline(&pts, 1.2, accent, 0.9);
            s.sphere(p, 0.18 + 0.02 * v, 10, accent, 0.7);
        }
        // 7 String landscape: rugged potential with many minima.
        7 => {
            let amp = 0.35 + 0.05 * v;
            s.height_field(
                16,
                2.0,
                |x, z| amp * ((1.2 * x).sin() * (1.1 * z).cos()) + 0.12 * (2.2 * x + 0.5 * z).sin(),
                base,
                0.16,
            );
            for i in 0..18 {
                let x = hash_signed(seed, i * 2) * 1.8;
                let z = hash_signed(seed, i * 2 + 1) * 1.8;
                let y =
                    amp * ((1.2 * x).sin() * (1.1 * z).cos()) + 0.12 * (2.2 * x + 0.5 * z).sin();
                s.point(V3::new(x, y + 0.02, z), 2.0, accent, 0.7);
            }
        }
        // 8 Eternal inflation: endlessly branching bubble lattice.
        8 => {
            for i in 0..3 {
                for j in 0..3 {
                    for l in 0..2 {
                        let c = V3::new(i as f32 - 1.0, j as f32 - 1.0, l as f32 * 1.2 - 0.6);
                        let r = 0.25 + 0.22 * hash01(seed, (i * 9 + j * 3 + l) as u64) + 0.02 * v;
                        s.sphere(c, r, 8, base, 0.55);
                        if hash01(seed, (i * 7 + j) as u64) > 0.55 {
                            s.sphere(c.add(V3::new(0.0, r * 0.6, 0.0)), r * 0.45, 6, accent, 0.5);
                        }
                    }
                }
            }
        }
        // 9 Bubble multiverse: nucleated bubbles and collision cones.
        9 => {
            let centers = [
                V3::new(-1.0, 0.2, 0.0),
                V3::new(0.8, -0.3, 0.6),
                V3::new(0.2, 0.8, -0.7),
                V3::new(1.1, 0.7, 0.4),
            ];
            for (i, c) in centers.iter().enumerate() {
                s.sphere(*c, 0.45 + 0.05 * v, 10, base, 0.6);
                if i > 0 {
                    s.line(centers[0], *c, 0.7, accent, 0.4);
                    let mid = centers[0].add(*c).scale(0.5);
                    s.ring_y(mid, 0.18, 16, accent, 0.5);
                }
            }
        }
        // 10 CCC: conformal hourglass through successive aeons.
        10 => {
            let waist = 0.3 + 0.05 * v;
            let radius = |y: f32| (waist + 0.9 * (y * HALF / 1.6).cos().abs()).max(0.15);
            for i in 0..24 {
                let y = -1.6 + 3.2 * i as f32 / 23.0;
                s.ring_y(V3::new(0.0, y, 0.0), radius(y), 30, base, 0.4);
            }
            for k in 0..12 {
                let a = TURN * k as f32 / 12.0;
                let mut pts = Vec::new();
                for i in 0..24 {
                    let y = -1.6 + 3.2 * i as f32 / 23.0;
                    let r = radius(y);
                    pts.push(V3::new(r * a.cos(), y, r * a.sin()));
                }
                s.polyline(&pts, 0.5, accent, 0.35);
            }
        }
        // 11 Holographic multiverse: boundary sphere and bulk points.
        11 => {
            s.sphere(V3::ZERO, 1.7, 20, base, 0.3);
            s.scatter(V3::ZERO, 1.25, 60, seed, accent, 0.55);
            for i in 0..24 {
                let p = V3::new(
                    hash_signed(seed, i * 3),
                    hash_signed(seed, i * 3 + 1),
                    hash_signed(seed, i * 3 + 2),
                );
                s.line(p.scale(0.9), p.normalized().scale(1.7), 0.35, accent, 0.25);
            }
        }
        // 12 Mirror matter: two facing sectors with a mixing interface.
        12 => {
            let gap = 0.5 + 0.05 * v;
            for &x in &[-gap, gap] {
                for i in 0..=8 {
                    let t = -1.5 + 3.0 * i as f32 / 8.0;
                    s.line(V3::new(x, -1.5, t), V3::new(x, 1.5, t), 0.5, base, 0.4);
                    s.line(V3::new(x, t, -1.5), V3::new(x, t, 1.5), 0.5, base, 0.4);
                }
            }
            for i in 0..20 {
                s.point(
                    V3::new(
                        0.0,
                        hash_signed(seed, i * 2) * 1.3,
                        hash_signed(seed, i * 2 + 1) * 1.3,
                    ),
                    1.6,
                    accent,
                    0.6,
                );
            }
        }
        // 13 Twin Higgs: two sectors linked by an exchange symmetry.
        13 => {
            let off = 0.55 + 0.04 * v;
            s.sphere(V3::new(-off, 0.0, 0.0), 0.9, 12, base, 0.55);
            s.sphere(V3::new(off, 0.0, 0.0), 0.9, 12, accent, 0.55);
            for i in 0..16 {
                let y = hash_signed(seed, i * 2) * 0.7;
                let z = hash_signed(seed, i * 2 + 1) * 0.7;
                s.line(V3::new(-off, y, z), V3::new(off, y, z), 0.4, base, 0.3);
            }
        }
        // 14 Dark-sector copies: nested sectors with portal points.
        14 => {
            for i in 0..3 {
                s.sphere(
                    V3::ZERO,
                    0.5 + 0.45 * i as f32,
                    10,
                    base,
                    0.45 - 0.08 * i as f32,
                );
            }
            s.sphere(V3::ZERO, 0.22, 8, accent, 0.8);
            for i in 0..16 {
                let p = V3::new(
                    hash_signed(seed, i * 3),
                    hash_signed(seed, i * 3 + 1),
                    hash_signed(seed, i * 3 + 2),
                )
                .normalized();
                s.point(p.scale(0.5 + 0.45 * (i % 3) as f32), 1.4, accent, 0.6);
            }
        }
        // 15 Bouncing cosmology: contraction to a neck and expansion.
        15 => {
            let a = 0.25 + 0.05 * v;
            s.revolve(
                -1.7,
                1.7,
                26,
                24,
                |t| (t * t + a * a).sqrt() * 0.6,
                base,
                0.45,
            );
        }
        // 16 No-boundary: a closing cap with no lower boundary.
        16 => {
            let cap = 1.15 + 0.05 * v;
            for i in 0..12 {
                let phi = HALF + HALF * i as f32 / 11.0;
                s.ring_y(
                    V3::new(0.0, cap * phi.cos() + 0.4, 0.0),
                    cap * phi.sin(),
                    26,
                    base,
                    0.45,
                );
            }
            for k in 0..12 {
                let a = TURN * k as f32 / 12.0;
                let mut pts = Vec::new();
                for i in 0..12 {
                    let phi = HALF + HALF * i as f32 / 11.0;
                    pts.push(V3::new(
                        cap * phi.sin() * a.cos(),
                        cap * phi.cos() + 0.4,
                        cap * phi.sin() * a.sin(),
                    ));
                }
                s.polyline(&pts, 0.5, accent, 0.3);
            }
            for i in 0..6 {
                s.arrow(
                    V3::new(0.0, 0.5 + 0.25 * i as f32 + 0.01 * v, 0.0),
                    V3::new(0.0, 0.75 + 0.25 * i as f32 + 0.01 * v, 0.0),
                    accent,
                    0.5,
                );
            }
        }
        // 17 Superspace quantum cosmology: a wavefunction over 3-geometries.
        17 => {
            let modes = 2 + t.variant as usize % 4;
            for i in 0..12 {
                for j in 0..12 {
                    for l in 0..5 {
                        let x = -1.5 + 3.0 * i as f32 / 11.0;
                        let z = -1.5 + 3.0 * j as f32 / 11.0;
                        let y = 0.4
                            * ((modes as f32 * 1.1 * x).sin() * (modes as f32 * 0.8 * z).cos())
                            * ((l as f32 + 1.0) * 0.3).exp();
                        if hash01(seed, (i * 100 + j * 10 + l) as u64) < 0.35 {
                            s.point(
                                V3::new(x, y, z),
                                0.8 + 1.2 * hash01(seed, (i + j + l) as u64),
                                accent,
                                0.35,
                            );
                        }
                    }
                }
            }
        }
        // 18 Black-hole baby universes: offspring budding from a parent.
        18 => {
            s.sphere(V3::ZERO, 1.0, 14, base, 0.55);
            for i in 0..8 {
                let dir = V3::new(
                    hash_signed(seed, i * 3),
                    hash_signed(seed, i * 3 + 1),
                    hash_signed(seed, i * 3 + 2),
                )
                .normalized();
                let end = dir.scale(1.35 + 0.1 * hash01(seed, i));
                s.line(dir.scale(0.9), end, 0.8, base, 0.5);
                s.sphere(end, 0.18 + 0.12 * hash01(seed, i + 50), 8, accent, 0.6);
            }
        }
        // 19 Decoherence: branches plus a crowded environment of records.
        19 => {
            let depth = 3 + t.variant % 3;
            s.tree(
                V3::new(0.0, -1.2, 0.0),
                V3::new(0.0, 1.0, 0.0),
                0.8,
                depth,
                2,
                0.6,
                seed,
                base,
                0.7,
            );
            s.scatter(
                V3::new(0.0, 0.3, 0.0),
                1.3,
                80 + 10 * t.variant as usize,
                seed ^ 0x77,
                accent,
                0.35,
            );
        }
        // 20 Thick-brane stack: several finite-width branes.
        20 => {
            let n = 3 + t.variant as usize % 4;
            for i in 0..n {
                let y = -1.2 + 2.4 * i as f32 / (n - 1) as f32 + 0.01 * v;
                let thick = 0.08 + 0.02 * i as f32;
                s.brane(y - thick, 1.8, 8, base, 0.35);
                s.brane(y + thick, 1.8, 8, base, 0.35);
                s.ring_y(V3::new(0.0, y, 0.0), 1.0 + 0.02 * v, 24, accent, 0.25);
            }
        }
        // 21 Axion landscape: cosine potential with a tilt.
        21 => {
            let periods = 2.0 + 0.5 * v;
            s.height_field(
                16,
                2.0,
                |x, z| 0.45 * (periods * 1.2 * x).cos() + 0.1 * z,
                base,
                0.18,
            );
            for i in 0..14 {
                let x = -1.8 + 3.6 * i as f32 / 13.0;
                let z = hash_signed(seed, i as u64) * 1.6;
                let y = 0.45 * (periods * 1.2 * x).cos() + 0.1 * z;
                s.point(V3::new(x, y + 0.02, z), 1.8, accent, 0.7);
            }
        }
        // 22 Vacuum decay: a bubble in a false-vacuum plateau.
        22 => {
            s.height_field(
                16,
                2.0,
                |x, z| {
                    let r2 = x * x + z * z;
                    0.5 - 0.8 * (-r2 * 1.4).exp() + 0.06 * (3.0 * x).sin()
                },
                base,
                0.16,
            );
            s.sphere(V3::new(0.0, -0.1, 0.0), 0.25 + 0.03 * v, 10, accent, 0.65);
            s.arrow(V3::new(0.9, 0.7, 0.2), V3::new(0.35, 0.1, 0.0), accent, 0.6);
        }
        // 23 Anthropic measure: observer-weighted point cloud.
        23 => {
            for i in 0..600 {
                let p = V3::new(
                    hash_signed(seed, i * 3),
                    hash_signed(seed, i * 3 + 1),
                    hash_signed(seed, i * 3 + 2),
                )
                .scale(1.6);
                let w = (-p.length() * p.length() * 0.9).exp();
                if hash01(seed, i + 5000) < w {
                    s.point(p, 0.8 + 1.4 * w, accent, 0.25 + 0.5 * w);
                }
            }
            s.ring_y(V3::ZERO, 0.9, 36, base, 0.6);
            s.sphere(V3::ZERO, 0.9, 16, base, 0.25);
        }
        // 24 Interacting braneworld: screened cross-brane field lines.
        24 => {
            let h = 0.3 + 0.05 * v;
            let m = 0.5 + 0.35 * v;
            s.brane(-h, 2.1, 10, base, 0.5);
            s.brane(h, 2.1, 10, base, 0.5);
            for i in 0..14 {
                let x = -1.8 + 3.6 * i as f32 / 13.0;
                let k = (1.0 + i as f32 * 0.6).min(8.0);
                let kappa = (k * k + m * m).sqrt();
                let opacity = (-kappa * 2.0 * h).exp().max(0.02);
                s.line(
                    V3::new(x, -h, 0.0),
                    V3::new(x * 0.9, h, 0.0),
                    0.7,
                    accent,
                    opacity,
                );
            }
        }
        _ => unreachable!("family index is always < 25"),
    }

    let (focus, scale) = focus_for(t.family);
    overlay(&mut s, t.probe, focus, scale, accent, seed);
    s
}

/// Where the probe overlay sits, and how big it is, per family.
fn focus_for(family: u8) -> (V3, f32) {
    match family {
        0 | 1 | 2 | 20 | 24 => (V3::ZERO, 1.7),
        3 => (V3::ZERO, 1.3),
        4 | 5 | 6 | 19 => (V3::new(0.0, 0.5, 0.0), 0.6),
        7 | 21 | 22 => (V3::new(0.0, 0.8, 0.0), 1.4),
        8 | 9 | 18 => (V3::ZERO, 2.0),
        15 | 16 => (V3::ZERO, 1.1),
        _ => (V3::ZERO, 1.3),
    }
}

/// Probe-channel overlay: the same hypothesis family looks different when
/// asking a gravitational, cosmological, quantum, particle or tabletop
/// question.
fn overlay(s: &mut Scene, probe: u8, center: V3, scale: f32, accent: crate::scene::Rgb, seed: u64) {
    match probe {
        0 => {
            for i in 0..4 {
                s.ring_y(
                    center,
                    scale * (0.3 + 0.2 * i as f32),
                    28,
                    accent,
                    0.55 - 0.1 * i as f32,
                );
            }
        }
        1 => {
            for k in 0..8 {
                let a = TURN * k as f32 / 8.0;
                let d = V3::new(a.cos(), 0.0, a.sin());
                s.arrow(
                    center.add(d.scale(scale * 0.4)),
                    center.add(d.scale(scale)),
                    accent,
                    0.45,
                );
            }
        }
        2 => {
            let mut pts = Vec::new();
            for i in 0..70 {
                let x = -scale + 2.0 * scale * i as f32 / 69.0;
                pts.push(center.add(V3::new(x, 0.12 * (x * 7.0).sin(), 0.0)));
            }
            s.polyline(&pts, 0.9, accent, 0.6);
        }
        3 => {
            for i in 0..16 {
                let p = center.add(
                    V3::new(
                        hash_signed(seed, i * 3),
                        hash_signed(seed, i * 3 + 1),
                        hash_signed(seed, i * 3 + 2),
                    )
                    .scale(scale),
                );
                s.point(p, 1.3, accent, 0.6);
                let q = p.add(
                    V3::new(
                        hash_signed(seed, i + 200),
                        hash_signed(seed, i + 300),
                        hash_signed(seed, i + 400),
                    )
                    .scale(0.14),
                );
                s.line(p, q, 0.5, accent, 0.5);
            }
        }
        _ => {
            let base = center.add(V3::new(0.0, -scale, 0.0));
            s.ring_y(base, scale * 0.5, 34, accent, 0.6);
            s.ring_y(base, scale * 0.32, 34, accent, 0.4);
            for k in 0..12 {
                let a = TURN * k as f32 / 12.0;
                s.line(
                    base.add(V3::new(scale * 0.32 * a.cos(), 0.0, scale * 0.32 * a.sin())),
                    base.add(V3::new(scale * 0.5 * a.cos(), 0.0, scale * 0.5 * a.sin())),
                    0.5,
                    accent,
                    0.5,
                );
            }
        }
    }
}
