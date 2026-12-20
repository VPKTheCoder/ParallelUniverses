//! A tiny software 3D renderer that emits SVG.
//!
//! No GPU, no browser, no dependency: primitives are transformed by a
//! perspective camera, depth-sorted with the painter's algorithm, and written
//! as SVG polygons, lines and circles. Scenes are schematic illustrations of
//! a hypothesis, not numerical simulations.

use core::f32::consts::{PI, TAU};
use core::fmt::Write as _;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct V3 {
    pub x: f32,
    pub y: f32,
    pub z: f32,
}

impl V3 {
    pub const fn new(x: f32, y: f32, z: f32) -> Self {
        Self { x, y, z }
    }

    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);

    #[allow(clippy::should_implement_trait)] // concise vector ops, not operator overloading
    pub fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }

    pub fn scale(self, s: f32) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }

    pub fn dot(self, o: Self) -> f32 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    pub fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    pub fn length(self) -> f32 {
        self.dot(self).sqrt()
    }

    pub fn normalized(self) -> Self {
        let n = self.length();
        if n > 1e-6 {
            self.scale(1.0 / n)
        } else {
            Self::new(0.0, 1.0, 0.0)
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rgb(pub u8, pub u8, pub u8);

impl Rgb {
    pub fn mix(self, other: Self, t: f32) -> Self {
        let t = t.clamp(0.0, 1.0);
        let f = |a: u8, b: u8| (a as f32 * (1.0 - t) + b as f32 * t).round() as u8;
        Self(f(self.0, other.0), f(self.1, other.1), f(self.2, other.2))
    }

    pub fn lighten(self, t: f32) -> Self {
        self.mix(Self(255, 255, 255), t)
    }
}

/// Muted hue wheel used to give every family a distinct but quiet color.
pub fn hsl(h: f32, s: f32, l: f32) -> Rgb {
    let h = h.rem_euclid(1.0) * 6.0;
    let c = (1.0 - (2.0 * l - 1.0).abs()) * s;
    let x = c * (1.0 - (h % 2.0 - 1.0).abs());
    let (r, g, b) = match h as u32 {
        0 => (c, x, 0.0),
        1 => (x, c, 0.0),
        2 => (0.0, c, x),
        3 => (0.0, x, c),
        4 => (x, 0.0, c),
        _ => (c, 0.0, x),
    };
    let m = l - c / 2.0;
    let q = |v: f32| ((v + m) * 255.0).round().clamp(0.0, 255.0) as u8;
    Rgb(q(r), q(g), q(b))
}

pub const INK: Rgb = Rgb(23, 23, 22);
pub const MUTED: Rgb = Rgb(111, 107, 100);

/// A stable, low-saturation color per family: golden-angle hues.
pub fn family_color(family: u8) -> Rgb {
    hsl(family as f32 * 0.618_034, 0.32, 0.40)
}

/// A probe tint blended into the family color.
pub fn probe_color(probe: u8, base: Rgb) -> Rgb {
    let tint = match probe {
        0 => Rgb(31, 108, 159), // gravitational: blue
        1 => Rgb(138, 93, 0),   // cosmological: amber
        2 => Rgb(52, 101, 56),  // quantum: green
        3 => Rgb(159, 47, 45),  // particle: rose
        _ => Rgb(70, 68, 62),   // tabletop: graphite
    };
    base.mix(tint, 0.45)
}

#[derive(Clone, Copy, Debug)]
pub enum Prim {
    Point {
        p: V3,
        r: f32,
        color: Rgb,
        opacity: f32,
    },
    Line {
        a: V3,
        b: V3,
        width: f32,
        color: Rgb,
        opacity: f32,
    },
    Quad {
        p: [V3; 4],
        color: Rgb,
        opacity: f32,
    },
}

/// A drawable 3D scene with a short caption and a full accessible title.
pub struct Scene {
    pub prims: Vec<Prim>,
    pub caption: String,
    pub title: String,
}

impl Scene {
    pub fn new() -> Self {
        Self {
            prims: Vec::with_capacity(256),
            caption: String::new(),
            title: String::new(),
        }
    }

    pub fn point(&mut self, p: V3, r: f32, color: Rgb, opacity: f32) {
        self.prims.push(Prim::Point {
            p,
            r,
            color,
            opacity,
        });
    }

    pub fn line(&mut self, a: V3, b: V3, width: f32, color: Rgb, opacity: f32) {
        self.prims.push(Prim::Line {
            a,
            b,
            width,
            color,
            opacity,
        });
    }

    pub fn quad(&mut self, p: [V3; 4], color: Rgb, opacity: f32) {
        self.prims.push(Prim::Quad { p, color, opacity });
    }

    pub fn polyline(&mut self, pts: &[V3], width: f32, color: Rgb, opacity: f32) {
        for pair in pts.windows(2) {
            self.line(pair[0], pair[1], width, color, opacity);
        }
    }

    /// A grid plane at height `y`, spanning `[-half, half]` in x and z.
    pub fn brane(&mut self, y: f32, half: f32, n: usize, color: Rgb, opacity: f32) {
        for i in 0..=n {
            let t = -half + 2.0 * half * i as f32 / n as f32;
            self.line(
                V3::new(-half, y, t),
                V3::new(half, y, t),
                0.55,
                color,
                opacity,
            );
            self.line(
                V3::new(t, y, -half),
                V3::new(t, y, half),
                0.55,
                color,
                opacity,
            );
        }
    }

    /// A horizontal ring at height `y` (in the xz plane).
    pub fn ring_y(&mut self, center: V3, r: f32, segments: usize, color: Rgb, opacity: f32) {
        for j in 0..segments {
            let a0 = TAU * j as f32 / segments as f32;
            let a1 = TAU * (j + 1) as f32 / segments as f32;
            self.line(
                center.add(V3::new(r * a0.cos(), 0.0, r * a0.sin())),
                center.add(V3::new(r * a1.cos(), 0.0, r * a1.sin())),
                0.6,
                color,
                opacity,
            );
        }
    }

    /// Gyroscope-style wire sphere: three orthogonal circle families.
    pub fn sphere(&mut self, center: V3, r: f32, segments: usize, color: Rgb, opacity: f32) {
        for axis in 0..3 {
            for j in 0..segments {
                let a0 = TAU * j as f32 / segments as f32;
                let a1 = TAU * (j + 1) as f32 / segments as f32;
                let (u0, v0) = (r * a0.cos(), r * a0.sin());
                let (u1, v1) = (r * a1.cos(), r * a1.sin());
                let p0 = match axis {
                    0 => V3::new(u0, v0, 0.0),
                    1 => V3::new(0.0, u0, v0),
                    _ => V3::new(u0, 0.0, v0),
                };
                let p1 = match axis {
                    0 => V3::new(u1, v1, 0.0),
                    1 => V3::new(0.0, u1, v1),
                    _ => V3::new(u1, 0.0, v1),
                };
                self.line(center.add(p0), center.add(p1), 0.5, color, opacity);
            }
        }
    }

    /// A surface of revolution around the y axis: `radius(t)` at height `t`.
    #[allow(clippy::too_many_arguments)]
    pub fn revolve(
        &mut self,
        t_min: f32,
        t_max: f32,
        rings: usize,
        segments: usize,
        radius: impl Fn(f32) -> f32,
        color: Rgb,
        opacity: f32,
    ) {
        let mut prev: Option<(f32, f32)> = None;
        for i in 0..rings {
            let t = t_min + (t_max - t_min) * i as f32 / (rings - 1) as f32;
            let r = radius(t).max(0.02);
            if let Some((pt, pr)) = prev {
                for j in 0..segments {
                    let a0 = TAU * j as f32 / segments as f32;
                    let a1 = TAU * (j + 1) as f32 / segments as f32;
                    self.line(
                        V3::new(pr * a0.cos(), pt, pr * a0.sin()),
                        V3::new(r * a0.cos(), t, r * a0.sin()),
                        0.5,
                        color,
                        opacity,
                    );
                    self.line(
                        V3::new(r * a0.cos(), t, r * a0.sin()),
                        V3::new(r * a1.cos(), t, r * a1.sin()),
                        0.5,
                        color,
                        opacity * 0.8,
                    );
                }
            }
            prev = Some((t, r));
        }
    }

    /// Recursive 3D branch structure.
    #[allow(clippy::too_many_arguments)]
    pub fn tree(
        &mut self,
        root: V3,
        dir: V3,
        len: f32,
        depth: u8,
        branches: usize,
        spread: f32,
        seed: u64,
        color: Rgb,
        opacity: f32,
    ) {
        if depth == 0 {
            self.point(root, 1.5, color, opacity);
            return;
        }
        let end = root.add(dir.scale(len));
        self.line(root, end, 1.0, color, opacity);
        for b in 0..branches {
            let angle = spread * (0.35 + 0.65 * hash01(seed, b as u64));
            let roll = TAU * hash01(seed, 100 + b as u64);
            let nd = rotate_away(dir, angle, roll);
            self.tree(
                end,
                nd,
                len * 0.72,
                depth - 1,
                branches,
                spread * 0.92,
                seed.wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(b as u64),
                color,
                opacity * 0.88,
            );
        }
    }

    /// Height field as translucent quads.
    pub fn height_field(
        &mut self,
        n: usize,
        half: f32,
        height: impl Fn(f32, f32) -> f32,
        color: Rgb,
        opacity: f32,
    ) {
        for i in 0..n {
            for j in 0..n {
                let x0 = -half + 2.0 * half * i as f32 / n as f32;
                let x1 = -half + 2.0 * half * (i + 1) as f32 / n as f32;
                let z0 = -half + 2.0 * half * j as f32 / n as f32;
                let z1 = -half + 2.0 * half * (j + 1) as f32 / n as f32;
                let p = |x: f32, z: f32| V3::new(x, height(x, z), z);
                self.quad([p(x0, z0), p(x1, z0), p(x1, z1), p(x0, z1)], color, opacity);
            }
        }
    }

    /// Scattered points in a ball, deterministic per seed.
    pub fn scatter(
        &mut self,
        center: V3,
        radius: f32,
        count: usize,
        seed: u64,
        color: Rgb,
        opacity: f32,
    ) {
        for i in 0..count {
            let p = center.add(
                V3::new(
                    hash_signed(seed, i as u64 * 3),
                    hash_signed(seed, i as u64 * 3 + 1),
                    hash_signed(seed, i as u64 * 3 + 2),
                )
                .scale(radius),
            );
            self.point(p, 1.1 + 1.4 * hash01(seed, i as u64 + 900), color, opacity);
        }
    }

    /// Line with a small arrowhead.
    pub fn arrow(&mut self, a: V3, b: V3, color: Rgb, opacity: f32) {
        self.line(a, b, 0.8, color, opacity);
        let d = b.sub(a).normalized();
        let side = d.cross(V3::new(0.0, 1.0, 0.0)).normalized().scale(0.08);
        let back = b.sub(d.scale(0.14));
        self.line(b, back.add(side), 0.7, color, opacity);
        self.line(b, back.sub(side), 0.7, color, opacity);
    }

    /// Compact line encoding consumed by the interactive viewer:
    /// `p x y z r cr cg cb o`,
    /// `l ax ay az bx by bz w cr cg cb o`,
    /// `q x1 y1 z1 ... x4 y4 z4 cr cg cb o`.
    pub fn encode(&self) -> String {
        let mut out = String::with_capacity(self.prims.len() * 56);
        for prim in &self.prims {
            match prim {
                Prim::Point {
                    p,
                    r,
                    color,
                    opacity,
                } => {
                    writeln!(
                        out,
                        "p {:.2} {:.2} {:.2} {:.2} {} {} {} {:.2}",
                        p.x, p.y, p.z, r, color.0, color.1, color.2, opacity
                    )
                    .expect("String write");
                }
                Prim::Line {
                    a,
                    b,
                    width,
                    color,
                    opacity,
                } => {
                    writeln!(
                        out,
                        "l {:.2} {:.2} {:.2} {:.2} {:.2} {:.2} {:.2} {} {} {} {:.2}",
                        a.x, a.y, a.z, b.x, b.y, b.z, width, color.0, color.1, color.2, opacity
                    )
                    .expect("String write");
                }
                Prim::Quad { p, color, opacity } => {
                    write!(out, "q").expect("String write");
                    for q in p {
                        write!(out, " {:.2} {:.2} {:.2}", q.x, q.y, q.z).expect("String write");
                    }
                    writeln!(out, " {} {} {} {:.2}", color.0, color.1, color.2, opacity)
                        .expect("String write");
                }
            }
        }
        out
    }

    /// Counts of (points, lines, quads), used to validate the viewer encoding.
    pub fn kind_counts(&self) -> (usize, usize, usize) {
        let mut counts = (0, 0, 0);
        for prim in &self.prims {
            match prim {
                Prim::Point { .. } => counts.0 += 1,
                Prim::Line { .. } => counts.1 += 1,
                Prim::Quad { .. } => counts.2 += 1,
            }
        }
        counts
    }

    /// Axis-aligned bounds over every primitive vertex.
    pub fn bounds(&self) -> (V3, f32) {
        let mut lo = V3::new(f32::INFINITY, f32::INFINITY, f32::INFINITY);
        let mut hi = V3::new(f32::NEG_INFINITY, f32::NEG_INFINITY, f32::NEG_INFINITY);
        let mut visit = |p: V3| {
            lo = V3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = V3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        };
        for prim in &self.prims {
            match prim {
                Prim::Point { p, .. } => visit(*p),
                Prim::Line { a, b, .. } => {
                    visit(*a);
                    visit(*b);
                }
                Prim::Quad { p, .. } => p.iter().for_each(|&q| visit(q)),
            }
        }
        if !lo.x.is_finite() {
            return (V3::ZERO, 1.0);
        }
        let center = V3::new(
            (lo.x + hi.x) / 2.0,
            (lo.y + hi.y) / 2.0,
            (lo.z + hi.z) / 2.0,
        );
        let radius = hi.sub(lo).length() / 2.0;
        (center, radius.max(0.2))
    }

    /// Fingerprint of all primitive geometry and color, used to prove that
    /// no two generated scenes are identical.
    pub fn signature(&self) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        let mut mix = |v: f32| {
            h ^= v.to_bits() as u64;
            h = h.wrapping_mul(0x100_0000_01b3);
        };
        for prim in &self.prims {
            match prim {
                Prim::Point {
                    p,
                    r,
                    color,
                    opacity,
                } => {
                    mix(0.0);
                    for v in [
                        p.x,
                        p.y,
                        p.z,
                        *r,
                        *opacity,
                        color.0 as f32,
                        color.1 as f32,
                        color.2 as f32,
                    ] {
                        mix(v);
                    }
                }
                Prim::Line {
                    a,
                    b,
                    width,
                    color,
                    opacity,
                } => {
                    mix(1.0);
                    for v in [
                        a.x,
                        a.y,
                        a.z,
                        b.x,
                        b.y,
                        b.z,
                        *width,
                        *opacity,
                        color.0 as f32,
                        color.1 as f32,
                        color.2 as f32,
                    ] {
                        mix(v);
                    }
                }
                Prim::Quad { p, color, opacity } => {
                    mix(2.0);
                    for q in p {
                        for v in [q.x, q.y, q.z] {
                            mix(v);
                        }
                    }
                    for v in [*opacity, color.0 as f32, color.1 as f32, color.2 as f32] {
                        mix(v);
                    }
                }
            }
        }
        h
    }
}

impl Default for Scene {
    fn default() -> Self {
        Self::new()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub azimuth: f32,
    pub elevation: f32,
    pub fov_deg: f32,
}

impl Camera {
    pub fn for_family(family: u8) -> Self {
        Self {
            azimuth: 0.75 + family as f32 * 0.11,
            elevation: 0.30 + (family % 5) as f32 * 0.035,
            fov_deg: 40.0,
        }
    }
}

fn rotate_away(dir: V3, angle: f32, roll: f32) -> V3 {
    let helper = if dir.y.abs() < 0.9 {
        V3::new(0.0, 1.0, 0.0)
    } else {
        V3::new(1.0, 0.0, 0.0)
    };
    let u = dir.cross(helper).normalized();
    let v = dir.cross(u).normalized();
    dir.scale(angle.cos())
        .add(u.scale(roll.cos() * angle.sin()))
        .add(v.scale(roll.sin() * angle.sin()))
        .normalized()
}

pub fn hash01(seed: u64, index: u64) -> f32 {
    let mut x = seed.wrapping_add(index.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^= x >> 33;
    (x >> 40) as f32 / (1u64 << 24) as f32
}

pub fn hash_signed(seed: u64, index: u64) -> f32 {
    hash01(seed, index) * 2.0 - 1.0
}

fn escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            other => out.push(other),
        }
    }
    out
}

enum Proj {
    Point {
        x: f32,
        y: f32,
        r: f32,
        color: Rgb,
        opacity: f32,
    },
    Line {
        x1: f32,
        y1: f32,
        x2: f32,
        y2: f32,
        w: f32,
        color: Rgb,
        opacity: f32,
    },
    Quad {
        pts: [(f32, f32); 4],
        color: Rgb,
        opacity: f32,
    },
}

/// Project and rasterize a scene to a standalone SVG document.
pub fn render_svg(scene: &Scene, camera: &Camera, width: u32, height: u32) -> String {
    let (center, radius) = scene.bounds();
    let fov = camera.fov_deg.to_radians();
    let distance = radius / (fov / 2.0).tan() * 1.15;
    let dir = V3::new(
        camera.elevation.cos() * camera.azimuth.cos(),
        camera.elevation.sin(),
        camera.elevation.cos() * camera.azimuth.sin(),
    );
    let eye = center.add(dir.scale(distance));
    let forward = center.sub(eye).normalized();
    let world_up = V3::new(0.0, 1.0, 0.0);
    let right = forward.cross(world_up).normalized();
    let up = right.cross(forward).normalized();

    let w = width as f32;
    let h = height as f32;
    let focal = (h / 2.0) / (fov / 2.0).tan();

    let project = |p: V3| -> Option<(f32, f32, f32)> {
        let d = p.sub(eye);
        let depth = d.dot(forward);
        if depth <= 0.05 {
            return None;
        }
        let x = d.dot(right);
        let y = d.dot(up);
        Some((
            w / 2.0 + x * focal / depth,
            h / 2.0 - y * focal / depth,
            depth,
        ))
    };

    let mut items: Vec<(f32, Proj)> = Vec::with_capacity(scene.prims.len());
    for prim in &scene.prims {
        match *prim {
            Prim::Point {
                p,
                r,
                color,
                opacity,
            } => {
                if let Some((x, y, depth)) = project(p) {
                    let rr = (r * focal / depth).clamp(0.4, 6.0);
                    items.push((
                        depth,
                        Proj::Point {
                            x,
                            y,
                            r: rr,
                            color,
                            opacity,
                        },
                    ));
                }
            }
            Prim::Line {
                a,
                b,
                width,
                color,
                opacity,
            } => {
                if let (Some((x1, y1, d1)), Some((x2, y2, d2))) = (project(a), project(b)) {
                    items.push((
                        (d1 + d2) / 2.0,
                        Proj::Line {
                            x1,
                            y1,
                            x2,
                            y2,
                            w: width,
                            color,
                            opacity,
                        },
                    ));
                }
            }
            Prim::Quad { p, color, opacity } => {
                let pts: Vec<(f32, f32, f32)> = p.iter().filter_map(|&q| project(q)).collect();
                if pts.len() == 4 {
                    let depth = pts.iter().map(|q| q.2).sum::<f32>() / 4.0;
                    items.push((
                        depth,
                        Proj::Quad {
                            pts: [
                                (pts[0].0, pts[0].1),
                                (pts[1].0, pts[1].1),
                                (pts[2].0, pts[2].1),
                                (pts[3].0, pts[3].1),
                            ],
                            color,
                            opacity,
                        },
                    ));
                }
            }
        }
    }
    // Painter's algorithm: far first.
    items.sort_by(|a, b| b.0.total_cmp(&a.0));

    let mut out = String::with_capacity(items.len() * 64 + 512);
    writeln!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" width=\"{width}\" height=\"{height}\" role=\"img\" aria-labelledby=\"title desc\">"
    )
    .expect("String write");
    writeln!(out, "<title id=\"title\">{}</title>", escape(&scene.title)).expect("String write");
    writeln!(
        out,
        "<desc id=\"desc\">Schematic 3D illustration, not a numerical simulation.</desc>"
    )
    .expect("String write");
    writeln!(
        out,
        "<rect width=\"{width}\" height=\"{height}\" fill=\"#f7f6f3\"/>"
    )
    .expect("String write");
    writeln!(
        out,
        "<g stroke-linecap=\"round\" stroke-linejoin=\"round\">"
    )
    .expect("String write");
    for (_, item) in &items {
        match item {
            Proj::Point {
                x,
                y,
                r,
                color,
                opacity,
            } => {
                writeln!(
                    out,
                    "<circle cx=\"{x:.0}\" cy=\"{y:.0}\" r=\"{r:.1}\" fill=\"rgb({},{},{})\" fill-opacity=\"{opacity:.2}\"/>",
                    color.0, color.1, color.2
                )
                .expect("String write");
            }
            Proj::Line {
                x1,
                y1,
                x2,
                y2,
                w,
                color,
                opacity,
            } => {
                writeln!(
                    out,
                    "<line x1=\"{x1:.0}\" y1=\"{y1:.0}\" x2=\"{x2:.0}\" y2=\"{y2:.0}\" stroke=\"rgb({},{},{})\" stroke-opacity=\"{opacity:.2}\" stroke-width=\"{w:.1}\"/>",
                    color.0, color.1, color.2
                )
                .expect("String write");
            }
            Proj::Quad {
                pts,
                color,
                opacity,
            } => {
                write!(
                    out,
                    "<polygon points=\"{:.0},{:.0} {:.0},{:.0} {:.0},{:.0} {:.0},{:.0}\" fill=\"rgb({},{},{})\" fill-opacity=\"{opacity:.2}\" stroke=\"rgb({},{},{})\" stroke-opacity=\"{:.2}\" stroke-width=\"0.4\"/>",
                    pts[0].0, pts[0].1, pts[1].0, pts[1].1, pts[2].0, pts[2].1, pts[3].0, pts[3].1,
                    color.0, color.1, color.2, color.0, color.1, color.2, opacity * 0.6
                )
                .expect("String write");
            }
        }
    }
    writeln!(out, "</g>").expect("String write");
    writeln!(
        out,
        "<text x=\"20\" y=\"{}\" font-family=\"Consolas, monospace\" font-size=\"10.5\" fill=\"#6f6b64\">{}</text>",
        height - 14,
        escape(&scene.caption)
    )
    .expect("String write");
    writeln!(out, "</svg>").expect("String write");
    out
}

/// Rotate `angle` around the unit circle in the plane orthogonal to `axis`.
pub fn ring_point(axis_y: f32, radius: f32, angle: f32) -> V3 {
    V3::new(radius * angle.cos(), axis_y, radius * angle.sin())
}

/// A full turn, exposed so templates do not repeat the constant.
pub const TURN: f32 = TAU;

/// Half a turn.
pub const HALF: f32 = PI;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vector_algebra() {
        let a = V3::new(1.0, 2.0, 3.0);
        let b = V3::new(-1.0, 0.5, 2.0);
        assert!((a.dot(b) - 6.0).abs() < 1e-6);
        assert!((a.cross(b).dot(a)).abs() < 1e-6);
        assert!((V3::new(3.0, 4.0, 0.0).length() - 5.0).abs() < 1e-6);
    }

    #[test]
    fn hash_is_deterministic_and_spread() {
        assert_eq!(hash01(42, 7), hash01(42, 7));
        assert_ne!(hash01(42, 7), hash01(42, 8));
        let mut lo = 0;
        let mut hi = 0;
        for i in 0..1000 {
            if hash01(1, i) < 0.5 { lo += 1 } else { hi += 1 }
        }
        assert!(lo > 400 && hi > 400, "{lo} {hi}");
    }

    #[test]
    fn svg_is_well_formed_and_finite() {
        let mut s = Scene::new();
        s.title = "test <scene>".into();
        s.caption = "#0000 test".into();
        s.brane(0.0, 1.0, 4, INK, 0.5);
        s.sphere(V3::ZERO, 0.5, 8, INK, 0.5);
        let svg = render_svg(&s, &Camera::for_family(1), 320, 240);
        assert!(svg.starts_with("<svg"));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert!(!svg.contains("NaN"));
        assert!(!svg.contains("inf"));
        assert!(svg.contains("&lt;scene&gt;"));
        assert!(svg.contains("viewBox=\"0 0 320 240\""));
    }

    #[test]
    fn signature_changes_with_geometry() {
        let mut a = Scene::new();
        a.line(V3::ZERO, V3::new(1.0, 0.0, 0.0), 1.0, INK, 0.5);
        let mut b = Scene::new();
        b.line(V3::ZERO, V3::new(1.0, 0.0, 0.0), 1.0, INK, 0.5);
        assert_eq!(a.signature(), b.signature());
        b.line(V3::ZERO, V3::new(0.0, 1.0, 0.0), 1.0, INK, 0.5);
        assert_ne!(a.signature(), b.signature());
    }
}
