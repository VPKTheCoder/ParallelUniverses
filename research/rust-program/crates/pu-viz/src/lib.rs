#![forbid(unsafe_code)]
//! `pu-viz`: a 3D visual atlas of the hypothesis catalog.
//!
//! Every surviving hypothesis gets its own SVG, rendered by the software 3D
//! pipeline in [`scene`] from a family template in [`templates`]. Defective
//! entries are retired with a documented reason in [`verdict`]. A gallery
//! page indexes the atlas with filters and a 3D map of the hypothesis space.
//!
//! Memory: scenes are generated and written one at a time; no SVG is kept
//! after it is written. The only O(N) buffer is the gallery card markup.

pub mod scene;
pub mod templates;
pub mod verdict;

use std::fs;
use std::io;
use std::path::Path;

use core::fmt::Write as _;

use pu_core::catalog::{FAMILIES, PROBE_CHANNELS, all_theories};
use pu_core::score::{score, triage};
use pu_core::theory::{FAMILY_COUNT, THEORY_COUNT, Theory};

use scene::{Camera, Scene as Scene3, V3, family_color, render_svg};

pub const SVG_W: u32 = 720;
pub const SVG_H: u32 = 540;
pub const MAP_H: u32 = 700;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VizStats {
    /// SVGs written.
    pub generated: usize,
    /// Hypotheses that survive curation.
    pub kept: usize,
    /// Hypotheses retired with a documented reason.
    pub retired: usize,
}

/// Generate the whole atlas and gallery under `out`.
pub fn generate(out: &Path) -> io::Result<VizStats> {
    generate_n(out, None)
}

/// Same as [`generate`], but write at most `limit` SVGs (smoke tests).
/// Stats and the map always cover the full catalog.
pub fn generate_n(out: &Path, limit: Option<usize>) -> io::Result<VizStats> {
    fs::create_dir_all(out.join("h"))?;

    let mut kept_theories: Vec<Theory> = Vec::with_capacity(THEORY_COUNT);
    let mut retired = 0usize;
    for t in all_theories() {
        if verdict::retire(&t).is_some() {
            retired += 1;
        } else {
            kept_theories.push(t);
        }
    }
    let kept = kept_theories.len();
    let generate_count = limit.unwrap_or(kept).min(kept);

    // Frontier rank: hard to test but informative, the opposite corner from
    // the cheap-probe bias of the triage score. It is a navigation heuristic.
    let mut frontier: Vec<(u16, f32)> = kept_theories
        .iter()
        .map(|t| (t.id, t.info_gain * (1.0 - t.testability)))
        .collect();
    frontier.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let mut frontier_rank = vec![0u16; THEORY_COUNT];
    for (rank, (id, _)) in frontier.iter().enumerate() {
        frontier_rank[*id as usize] = rank as u16;
    }

    fs::create_dir_all(out.join("assets"))?;
    fs::write(out.join("assets").join("viewer.css"), VIEWER_CSS)?;
    fs::write(out.join("assets").join("viewer.js"), VIEWER_JS)?;

    let mut cards = String::with_capacity(generate_count * 700);
    for t in kept_theories.iter().take(generate_count) {
        let scene = templates::scene_for(t);
        let svg = render_svg(&scene, &Camera::for_family(t.family), SVG_W, SVG_H);
        fs::write(out.join("h").join(format!("{:04}.svg", t.id)), svg)?;
        fs::write(
            out.join(format!("view-{:04}.html", t.id)),
            viewer_html(t, &scene),
        )?;
        card(&mut cards, t, frontier_rank[t.id as usize]);
    }

    fs::write(out.join("map.svg"), map_svg())?;
    let stats = VizStats {
        generated: generate_count,
        kept,
        retired,
    };
    fs::write(out.join("index.html"), gallery_html(stats, &cards))?;
    Ok(stats)
}

fn html(s: &str) -> String {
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

fn card(out: &mut String, t: &Theory, frontier_rank: u16) {
    let svg = format!("h/{:04}.svg", t.id);
    let view = format!("view-{:04}.html", t.id);
    let alt = format!(
        "#{:04} {} / {} / {}: {}",
        t.id,
        t.family_spec().name,
        t.variant_name(),
        t.channel(),
        t.prediction()
    );
    let tri = triage(score(t));
    write!(
        out,
        "<figure class=\"card\" data-family=\"{}\" data-probe=\"{}\" data-frontier=\"{}\">
<a class=\"thumb\" href=\"{view}\"><img loading=\"lazy\" src=\"{svg}\" width=\"{SVG_W}\" height=\"{SVG_H}\" alt=\"{alt}\"></a>
<figcaption>
<span class=\"cap-top\"><span class=\"id\">#{:04}</span><span class=\"badge badge-{}\">{}</span></span>
<span class=\"fam\">{}</span>
<span class=\"meta\">{} · {}</span>
<span class=\"pred\">{}</span>
</figcaption>
</figure>
",
        t.family,
        t.probe,
        frontier_rank,
        t.id,
        tri.short().to_ascii_lowercase(),
        tri.short(),
        html(t.family_spec().name),
        html(t.variant_name()),
        html(t.channel()),
        html(t.prediction()),
        svg = svg,
        view = view,
        alt = html(&alt),
    )
    .expect("String write");
}

fn viewer_html(t: &Theory, scene: &Scene3) -> String {
    let camera = Camera::for_family(t.family);
    let tri = triage(score(t));
    let fam = t.family_spec();
    let mut out = String::with_capacity(scene.prims.len() * 56 + 2500);
    out.push_str("<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n");
    writeln!(
        out,
        "<title>#{:04} {} · 3D viewer</title>\n<link rel=\"stylesheet\" href=\"assets/viewer.css\">\n<script src=\"assets/viewer.js\" defer></script>\n</head>\n<body>",
        t.id,
        html(fam.name)
    )
    .expect("String write");
    out.push_str(
        "<header class=\"top\"><div class=\"wrap\">\n<a class=\"crumb\" href=\"index.html\">Visual atlas</a>\n",
    );
    writeln!(
        out,
        "<div class=\"meta\"><span class=\"tag\">{}</span><span class=\"mono\">#{:04} · family {} / 25</span></div>\n<h1>{}</h1>\n<p class=\"sub\">{} · {}</p>\n</div></header>",
        html(fam.domain),
        t.id,
        t.family as usize + 1,
        html(fam.name),
        html(t.variant_name()),
        html(t.channel())
    )
    .expect("String write");
    out.push_str("<main class=\"wrap\"><div class=\"viewer\">\n<div class=\"stage\">\n");
    writeln!(
        out,
        "<canvas id=\"view\" tabindex=\"0\" data-az=\"{:.3}\" data-el=\"{:.3}\" aria-label=\"Interactive 3D scene. Drag to rotate, use arrow keys, double-click to reset.\"></canvas>",
        camera.azimuth, camera.elevation
    )
    .expect("String write");
    out.push_str("<div class=\"stage-bar\"><span>Drag to rotate · arrows · double-click resets</span><button id=\"spin\" type=\"button\" aria-pressed=\"false\">Auto-rotate</button></div>\n</div>\n<aside>\n<h2>Hypothesis</h2>\n");
    writeln!(out, "<p class=\"pred\">{}</p>", html(t.prediction())).expect("String write");
    writeln!(
        out,
        "<dl><dt>Score</dt><dd>{:.3} <span class=\"badge badge-{}\">{}</span></dd><dt>Prior</dt><dd>{:.2}</dd><dt>Testability</dt><dd>{:.2}</dd><dt>Info gain</dt><dd>{:.2}</dd><dt>Cost tier</dt><dd>{}</dd></dl>",
        score(t),
        tri.short().to_ascii_lowercase(),
        tri.short(),
        t.prior,
        t.testability,
        t.info_gain,
        t.cost_tier
    )
    .expect("String write");
    out.push_str("<p class=\"note\">Schematic illustration, not a numerical simulation. The score is a heuristic triage value, not evidence.</p>\n</aside>\n</div></main>\n");
    out.push_str("<script id=\"scene-data\" type=\"text/plain\">\n");
    out.push_str(&scene.encode());
    out.push_str("</script>\n</body>\n</html>\n");
    out
}

fn family_anchor(f: u8) -> V3 {
    let n = FAMILY_COUNT as f32;
    let y = 1.0 - 2.0 * (f as f32 + 0.5) / n;
    let r = (1.0 - y * y).sqrt();
    let phi = f as f32 * 2.399_963;
    V3::new(r * phi.cos() * 3.0, y * 3.0, r * phi.sin() * 3.0)
}

fn theory_position(t: &Theory) -> V3 {
    let c = family_anchor(t.family);
    let radial = c.normalized();
    let helper = if radial.y.abs() < 0.9 {
        V3::new(0.0, 1.0, 0.0)
    } else {
        V3::new(1.0, 0.0, 0.0)
    };
    let u = radial.cross(helper).normalized();
    let w = radial.cross(u).normalized();
    let ring = 0.28 + 0.09 * t.variant as f32;
    let angle = scene::TURN * t.probe as f32 / 5.0 + t.variant as f32 * 0.5;
    c.add(u.scale(ring * angle.cos()))
        .add(w.scale(ring * angle.sin()))
        .add(radial.scale(0.12))
}

/// A 3D constellation of the hypothesis space: family anchors on a Fibonacci
/// sphere, members orbiting by variant and probe.
fn map_svg() -> String {
    let mut s = Scene3::new();
    s.title = "Hypothesis space map".into();
    s.caption = "25 family anchors on a sphere; each point is a kept hypothesis".into();
    for f in 0..FAMILY_COUNT {
        let c = family_anchor(f as u8);
        let color = family_color(f as u8);
        s.ring_y(c, 0.22, 16, color, 0.5);
        s.point(c, 0.07, color, 0.9);
    }
    for t in all_theories() {
        if verdict::retire(&t).is_some() {
            continue;
        }
        s.point(theory_position(&t), 0.035, family_color(t.family), 0.55);
    }
    let camera = Camera {
        azimuth: 0.9,
        elevation: 0.35,
        fov_deg: 38.0,
    };
    render_svg(&s, &camera, SVG_W, MAP_H)
}

fn gallery_html(stats: VizStats, cards: &str) -> String {
    let mut out = String::with_capacity(cards.len() + 24_000);
    out.push_str(
        "<!doctype html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>Parallel Universes · visual atlas</title>\n<meta name=\"description\" content=\"A 3D visual atlas of 1000 parallel-universe hypotheses.\">\n<style>",
    );
    out.push_str(GALLERY_CSS);
    out.push_str(
        "</style>\n</head>\n<body>\n<header class=\"top\"><div class=\"wrap\">\n<p class=\"eyebrow\">Parallel Universes · visual atlas</p>\n<h1>Every hypothesis, drawn in three dimensions.</h1>\n<p class=\"lede\">One SVG per surviving hypothesis, generated in Rust by a software 3D pipeline: no GPU, no browser, no dependencies. The drawings are schematic illustrations of each hypothesis, not numerical simulations.</p>\n",
    );
    writeln!(
        out,
        "<p class=\"stats\"><strong>{}</strong> illustrated · <strong>{}</strong> retired · <strong>{}</strong> catalogued</p>",
        stats.generated, stats.retired, THEORY_COUNT
    )
    .expect("String write");
    out.push_str(
        "</div></header>\n<main class=\"wrap\">\n<figure class=\"map-figure\"><img src=\"map.svg\" width=\"720\" height=\"700\" alt=\"3D map of the hypothesis space: 25 family anchors on a sphere with member hypotheses orbiting each anchor\"><figcaption>The hypothesis space in 3D. Each anchor is a family; nearby points are its variants and probe channels. The map is a navigation aid, not a claim of geometric structure.</figcaption></figure>\n<section class=\"controls\">\n<label class=\"field search\"><span>Search</span><input id=\"q\" type=\"search\" placeholder=\"Family, variant, prediction…\" autocomplete=\"off\"></label>\n<label class=\"field\"><span>Family</span><select id=\"family\"><option value=\"\">All families</option>",
    );
    for (i, fam) in FAMILIES.iter().enumerate() {
        write!(out, "<option value=\"{i}\">{}</option>", html(fam.name)).expect("String write");
    }
    out.push_str("</select></label>\n<label class=\"field\"><span>Probe</span><select id=\"probe\"><option value=\"\">All channels</option>");
    for (i, probe) in PROBE_CHANNELS.iter().enumerate() {
        write!(out, "<option value=\"{i}\">{}</option>", html(probe)).expect("String write");
    }
    out.push_str(
        "</select></label>\n<label class=\"field\"><span>Sort</span><select id=\"sort\"><option value=\"catalog\">Catalog order</option><option value=\"frontier\">Frontier (hard + informative)</option></select></label>\n<p class=\"count\" id=\"count\" aria-live=\"polite\">",
    );
    write!(out, "{} shown", stats.generated).expect("String write");
    out.push_str("</p>\n</section>\n<section class=\"grid\" id=\"grid\">\n");
    out.push_str(cards);
    out.push_str("</section>\n");
    out.push_str(&retired_section());
    out.push_str("</main>\n<footer class=\"footer\"><div class=\"wrap\"><p>Generated by <code>pu viz</code> from the same Rust catalog as the coordinator. Scores are heuristic triage values, not evidence.</p></div></footer>\n<script>");
    out.push_str(GALLERY_JS);
    out.push_str("</script>\n</body>\n</html>\n");
    out
}

fn retired_section() -> String {
    let mut out = String::new();
    let total: usize = verdict::RETIREMENTS.iter().map(|r| r.matches_count()).sum();
    out.push_str("<details class=\"retired\" id=\"retired\">\n<summary>Why entries are retired");
    write!(
        out,
        " <span class=\"summary-count\">{} rules · up to {} entries</span></summary>\n<ul>",
        verdict::RETIREMENTS.len(),
        total
    )
    .expect("String write");
    for rule in verdict::RETIREMENTS {
        let fam = &FAMILIES[rule.family as usize];
        let scope = match (rule.variant, rule.probe) {
            (Some(v), None) => format!("variant {v} · all probes"),
            (None, Some(p)) => format!("all variants · {}", PROBE_CHANNELS[p as usize]),
            (Some(v), Some(p)) => {
                format!("variant {v} · {}", PROBE_CHANNELS[p as usize])
            }
            (None, None) => "whole family".into(),
        };
        writeln!(
            out,
            "<li><span class=\"rule-head\"><strong>{}</strong> <span class=\"rule-scope\">{}</span> <span class=\"tag\">{}</span> <span class=\"rule-count\">{} removed</span></span><span class=\"rule-reason\">{}</span></li>",
            html(fam.name),
            html(&scope),
            rule.grounds.label(),
            rule.matches_count(),
            html(rule.reason)
        )
        .expect("String write");
    }
    out.push_str("</ul>\n<p class=\"rule-note\">Retirement means a documented defect (incoherent, non-observable, excluded, or a framework mismatch), not proof that a framework is false. Merely speculative entries stay in the atlas.</p>\n</details>\n");
    out
}

const GALLERY_CSS: &str = r#"
:root{--bg:#f7f6f3;--surface:#fffefb;--ink:#171716;--muted:#6f6b64;--faint:#9a968e;--line:#e6e3dc;--line-strong:#d5d1c8;--serif:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;--sans:"SF Pro Display","Segoe UI","Helvetica Neue",Helvetica,Arial,sans-serif;--mono:"SF Mono","Cascadia Mono",Consolas,monospace}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.6 var(--sans);-webkit-font-smoothing:antialiased}
.wrap{width:min(1180px,100% - 48px);margin-inline:auto}
.top{padding:64px 0 28px;border-bottom:1px solid var(--line)}
.eyebrow{margin:0 0 16px;font:0.66rem var(--mono);letter-spacing:.12em;text-transform:uppercase;color:var(--muted)}
h1{margin:0;font-family:var(--serif);font-weight:500;font-size:clamp(2.2rem,4.6vw,3.8rem);line-height:1.05;letter-spacing:-.035em;max-width:18ch;text-wrap:balance}
.lede{max-width:64ch;margin:18px 0 0;color:var(--muted);font-size:1.02rem}
.stats{margin:20px 0 0;font:0.72rem var(--mono);letter-spacing:.04em;text-transform:uppercase;color:var(--faint)}
.stats strong{color:var(--ink);font-weight:600}
main{padding:32px 0 64px}
.map-figure{margin:0 0 32px;border:1px solid var(--line);border-radius:10px;background:var(--surface);overflow:hidden}
.map-figure img{display:block;width:100%;height:auto}
.map-figure figcaption{padding:14px 18px;border-top:1px solid var(--line);font-size:.8rem;color:var(--muted)}
.controls{display:flex;flex-wrap:wrap;align-items:end;gap:14px;margin:0 0 22px}
.field{display:flex;flex-direction:column;gap:6px}
.field>span{font:0.6rem var(--mono);letter-spacing:.08em;text-transform:uppercase;color:var(--faint)}
.field.search{flex:1 1 280px}
.field.search input{width:100%}
input,select{font:inherit;font-size:.86rem;color:var(--ink);background:var(--surface);border:1px solid var(--line-strong);border-radius:6px;padding:9px 12px;min-height:38px}
input:focus-visible,select:focus-visible,a:focus-visible{outline:2px solid #2f5d4f;outline-offset:2px}
.count{margin:0 0 10px auto;font:0.68rem var(--mono);color:var(--muted)}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(270px,1fr));gap:16px}
.card{margin:0;background:var(--surface);border:1px solid var(--line);border-radius:10px;overflow:hidden;display:flex;flex-direction:column;transition:border-color .2s,box-shadow .2s}
.card:hover{border-color:var(--line-strong);box-shadow:0 2px 10px rgba(17,17,16,.045)}
.thumb{display:block;background:#f7f6f3;border-bottom:1px solid var(--line)}
.thumb img{display:block;width:100%;height:auto}
figcaption{padding:14px 16px 16px;display:flex;flex-direction:column;gap:4px}
.cap-top{display:flex;align-items:center;justify-content:space-between;gap:10px}
.id{font:0.7rem var(--mono);color:var(--faint)}
.badge{display:inline-block;min-width:20px;padding:1px 6px;border-radius:4px;font:600 0.62rem var(--mono);text-align:center;background:#f1efe9;color:#5f5b53}
.badge-a{background:#edf3ec;color:#346538}.badge-b{background:#e1f3fe;color:#1f6c9f}.badge-c{background:#fbf3db;color:#8a5d00}.badge-d{background:#fdebec;color:#9f2f2d}
.fam{font-family:var(--serif);font-size:1.06rem;line-height:1.2;letter-spacing:-.01em}
.meta{font:0.64rem var(--mono);letter-spacing:.05em;text-transform:uppercase;color:var(--faint)}
.pred{font-size:.8rem;line-height:1.4;color:var(--muted)}
.retired{margin-top:40px;border:1px solid var(--line);border-radius:10px;background:var(--surface);padding:0 22px}
.retired summary{cursor:pointer;padding:18px 0;font:0.72rem var(--mono);letter-spacing:.06em;text-transform:uppercase}
.summary-count{color:var(--faint)}
.retired ul{list-style:none;margin:0;padding:0 0 8px}
.retired li{padding:14px 0;border-top:1px solid var(--line);display:flex;flex-direction:column;gap:4px}
.rule-head{display:flex;flex-wrap:wrap;align-items:center;gap:8px;font-size:.9rem}
.rule-scope{font:0.66rem var(--mono);color:var(--muted)}
.rule-count{font:0.62rem var(--mono);text-transform:uppercase;letter-spacing:.06em;color:var(--faint)}
.tag{display:inline-block;padding:2px 8px;border-radius:999px;background:#f1efe9;color:#5f5b53;font:0.6rem var(--mono);letter-spacing:.05em;text-transform:uppercase}
.rule-reason{font-size:.84rem;color:var(--muted)}
.rule-note{font-size:.8rem;color:var(--muted);border-top:1px solid var(--line);padding:14px 0 18px;margin:0}
.footer{border-top:1px solid var(--line);padding:24px 0 40px;font-size:.76rem;color:var(--muted)}
.footer p{margin:0}
.footer code{font-family:var(--mono);font-size:.72rem;background:#f1efe9;padding:1px 5px;border-radius:3px}
@media (max-width:640px){.wrap{width:min(1180px,100% - 36px)}.top{padding-top:40px}.count{margin:0}}
@media (prefers-reduced-motion:reduce){.card{transition:none}}
"#;

const GALLERY_JS: &str = r#"
(() => {
  "use strict";
  const q = document.getElementById("q");
  const family = document.getElementById("family");
  const probe = document.getElementById("probe");
  const sort = document.getElementById("sort");
  const count = document.getElementById("count");
  const grid = document.getElementById("grid");
  if (!q || !family || !probe || !sort || !count || !grid) return;
  const cards = Array.from(grid.querySelectorAll(".card"));
  const apply = () => {
    const needle = q.value.trim().toLowerCase();
    let shown = 0;
    for (const card of cards) {
      const ok =
        (!needle || card.textContent.toLowerCase().includes(needle)) &&
        (!family.value || card.dataset.family === family.value) &&
        (!probe.value || card.dataset.probe === probe.value);
      card.hidden = !ok;
      if (ok) shown += 1;
    }
    count.textContent = shown + " shown";
    for (const card of cards) {
      card.style.order = sort.value === "frontier" ? card.dataset.frontier : "";
    }
  };
  q.addEventListener("input", apply);
  family.addEventListener("change", apply);
  probe.addEventListener("change", apply);
  sort.addEventListener("change", apply);
})();
"#;

const VIEWER_CSS: &str = r#"
:root{--bg:#f7f6f3;--surface:#fffefb;--ink:#171716;--muted:#6f6b64;--faint:#9a968e;--line:#e6e3dc;--line-strong:#d5d1c8;--serif:"Iowan Old Style","Palatino Linotype",Palatino,Georgia,serif;--sans:"SF Pro Display","Segoe UI","Helvetica Neue",Helvetica,Arial,sans-serif;--mono:"SF Mono","Cascadia Mono",Consolas,monospace}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.6 var(--sans);-webkit-font-smoothing:antialiased}
.wrap{width:min(1180px,100% - 48px);margin-inline:auto}
.top{padding:36px 0 24px;border-bottom:1px solid var(--line)}
.crumb{font:0.64rem var(--mono);letter-spacing:.08em;text-transform:uppercase;color:var(--muted);text-decoration:none}
.crumb:hover{color:var(--ink)}
.meta{display:flex;flex-wrap:wrap;align-items:center;gap:12px;margin:14px 0 10px}
.mono{font-family:var(--mono);font-size:.7rem;color:var(--faint)}
.tag{display:inline-block;padding:2px 8px;border-radius:999px;background:#f1efe9;color:#5f5b53;font:0.6rem var(--mono);letter-spacing:.05em;text-transform:uppercase}
h1{margin:0;font-family:var(--serif);font-weight:500;font-size:clamp(1.9rem,3.8vw,3rem);letter-spacing:-.03em;line-height:1.05}
.sub{margin:10px 0 0;color:var(--muted);font-size:.95rem}
main{padding:26px 0 56px}
.viewer{display:grid;grid-template-columns:minmax(0,1fr) 300px;gap:22px;align-items:start}
.stage{border:1px solid var(--line);border-radius:10px;background:var(--surface);overflow:hidden}
canvas{display:block;width:100%;height:min(66vh,620px);background:#f7f6f3;cursor:grab;touch-action:none;outline:none}
canvas.dragging{cursor:grabbing}
canvas:focus-visible{box-shadow:inset 0 0 0 2px #2f5d4f}
.stage-bar{display:flex;align-items:center;justify-content:space-between;gap:12px;padding:10px 14px;border-top:1px solid var(--line);font:0.64rem var(--mono);color:var(--faint);text-transform:uppercase;letter-spacing:.05em}
button{font:inherit;font-size:.62rem;letter-spacing:.05em;text-transform:uppercase;color:var(--ink);background:var(--surface);border:1px solid var(--line-strong);border-radius:5px;padding:6px 10px;cursor:pointer}
button[aria-pressed="true"]{background:var(--ink);border-color:var(--ink);color:#fff}
aside{border:1px solid var(--line);border-radius:10px;background:var(--surface);padding:20px}
aside h2{margin:0 0 10px;font:0.64rem var(--mono);letter-spacing:.08em;text-transform:uppercase;color:var(--faint)}
.pred{margin:0 0 16px;font-family:var(--serif);font-size:1.05rem;line-height:1.35;letter-spacing:-.01em}
dl{display:grid;grid-template-columns:1fr auto;gap:6px 12px;margin:0 0 16px;padding:14px 0;border-top:1px solid var(--line);border-bottom:1px solid var(--line);font-size:.82rem}
dt{color:var(--muted)}
dd{margin:0;text-align:right;font-family:var(--mono);font-size:.76rem}
.note{margin:0;font-size:.78rem;color:var(--muted)}
.badge{display:inline-block;min-width:20px;padding:1px 6px;border-radius:4px;font:600 .62rem var(--mono);text-align:center;background:#f1efe9;color:#5f5b53}
.badge-a{background:#edf3ec;color:#346538}.badge-b{background:#e1f3fe;color:#1f6c9f}.badge-c{background:#fbf3db;color:#8a5d00}.badge-d{background:#fdebec;color:#9f2f2d}
@media (max-width:900px){.viewer{grid-template-columns:1fr}.wrap{width:min(1180px,100% - 36px)}canvas{height:56vh}}
@media (prefers-reduced-motion:reduce){canvas{cursor:default}}
"#;

const VIEWER_JS: &str = r##"
(() => {
  "use strict";
  const canvas = document.getElementById("view");
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  const data = document.getElementById("scene-data");
  if (!ctx || !data) return;

  const prims = [];
  for (const line of data.textContent.split("\n")) {
    const text = line.trim();
    if (!text) continue;
    const parts = text.split(" ");
    prims.push({ kind: parts[0], n: parts.slice(1).map(Number) });
  }

  const lo = [Infinity, Infinity, Infinity];
  const hi = [-Infinity, -Infinity, -Infinity];
  const visit = (x, y, z) => {
    lo[0] = Math.min(lo[0], x); hi[0] = Math.max(hi[0], x);
    lo[1] = Math.min(lo[1], y); hi[1] = Math.max(hi[1], y);
    lo[2] = Math.min(lo[2], z); hi[2] = Math.max(hi[2], z);
  };
  for (const { kind, n } of prims) {
    if (kind === "p") visit(n[0], n[1], n[2]);
    else if (kind === "l") { visit(n[0], n[1], n[2]); visit(n[3], n[4], n[5]); }
    else for (let i = 0; i < 4; i++) visit(n[i * 3], n[i * 3 + 1], n[i * 3 + 2]);
  }
  const center = [0, 1, 2].map(i => (lo[i] + hi[i]) / 2);
  const radius = Math.max(0.2, Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) / 2);

  const AZ0 = Number(canvas.dataset.az) || 0.9;
  const EL0 = Number(canvas.dataset.el) || 0.35;
  let az = AZ0, el = EL0;
  let drag = null, auto = false, raf = 0;

  const norm = v => { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0]/l, v[1]/l, v[2]/l]; };
  const cross = (a, b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const dot = (a, b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];

  function camera(w, h) {
    const fov = 40 * Math.PI / 180;
    const dist = radius / Math.tan(fov / 2) * 1.15;
    const dir = [Math.cos(el)*Math.cos(az), Math.sin(el), Math.cos(el)*Math.sin(az)];
    const eye = [center[0]+dir[0]*dist, center[1]+dir[1]*dist, center[2]+dir[2]*dist];
    const fwd = norm([center[0]-eye[0], center[1]-eye[1], center[2]-eye[2]]);
    const right = norm(cross(fwd, [0, 1, 0]));
    const up = cross(right, fwd);
    return { eye, fwd, right, up, focal: (h/2) / Math.tan(fov/2), w, h };
  }

  const project = (p, cam) => {
    const d = [p[0]-cam.eye[0], p[1]-cam.eye[1], p[2]-cam.eye[2]];
    const depth = dot(d, cam.fwd);
    if (depth <= 0.05) return null;
    return [cam.w/2 + dot(d, cam.right)*cam.focal/depth, cam.h/2 - dot(d, cam.up)*cam.focal/depth, depth];
  };

  function draw() {
    const dpr = window.devicePixelRatio || 1;
    const w = Math.max(280, Math.floor(canvas.clientWidth));
    const h = Math.max(280, Math.floor(canvas.clientHeight));
    if (canvas.width !== Math.round(w*dpr) || canvas.height !== Math.round(h*dpr)) {
      canvas.width = Math.round(w*dpr);
      canvas.height = Math.round(h*dpr);
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#f7f6f3";
    ctx.fillRect(0, 0, w, h);
    const cam = camera(w, h);
    const items = [];
    for (const { kind, n } of prims) {
      if (kind === "p") {
        const q = project([n[0], n[1], n[2]], cam);
        if (q) items.push({ depth: q[2], kind, q, n });
      } else if (kind === "l") {
        const a = project([n[0], n[1], n[2]], cam);
        const b = project([n[3], n[4], n[5]], cam);
        if (a && b) items.push({ depth: (a[2]+b[2])/2, kind, a, b, n });
      } else {
        const q = [];
        for (let i = 0; i < 4; i++) {
          const v = project([n[i*3], n[i*3+1], n[i*3+2]], cam);
          if (v) q.push(v);
        }
        if (q.length === 4) items.push({ depth: q.reduce((s, v) => s + v[2], 0)/4, kind, q, n });
      }
    }
    items.sort((a, b) => b.depth - a.depth);
    for (const it of items) {
      const n = it.n;
      if (it.kind === "p") {
        ctx.globalAlpha = n[7];
        ctx.fillStyle = "rgb(" + n[4] + "," + n[5] + "," + n[6] + ")";
        ctx.beginPath();
        ctx.arc(it.q[0], it.q[1], Math.min(6, Math.max(0.5, n[3]*cam.focal/it.q[2])), 0, Math.PI*2);
        ctx.fill();
      } else if (it.kind === "l") {
        ctx.globalAlpha = n[10];
        ctx.strokeStyle = "rgb(" + n[7] + "," + n[8] + "," + n[9] + ")";
        ctx.lineWidth = Math.max(0.4, n[6]*(h/540));
        ctx.beginPath();
        ctx.moveTo(it.a[0], it.a[1]);
        ctx.lineTo(it.b[0], it.b[1]);
        ctx.stroke();
      } else {
        ctx.globalAlpha = n[15];
        ctx.fillStyle = "rgb(" + n[12] + "," + n[13] + "," + n[14] + ")";
        ctx.beginPath();
        ctx.moveTo(it.q[0][0], it.q[0][1]);
        for (let i = 1; i < 4; i++) ctx.lineTo(it.q[i][0], it.q[i][1]);
        ctx.closePath();
        ctx.fill();
        ctx.globalAlpha = n[15] * 0.6;
        ctx.strokeStyle = ctx.fillStyle;
        ctx.lineWidth = 0.4;
        ctx.stroke();
      }
    }
    ctx.globalAlpha = 1;
  }

  const clampEl = v => Math.max(-1.35, Math.min(1.35, v));
  canvas.addEventListener("pointerdown", e => {
    drag = [e.clientX, e.clientY];
    canvas.setPointerCapture(e.pointerId);
    canvas.classList.add("dragging");
  });
  canvas.addEventListener("pointermove", e => {
    if (!drag) return;
    az += (e.clientX - drag[0]) * 0.012;
    el = clampEl(el - (e.clientY - drag[1]) * 0.012);
    drag = [e.clientX, e.clientY];
    draw();
  });
  const end = () => { drag = null; canvas.classList.remove("dragging"); };
  canvas.addEventListener("pointerup", end);
  canvas.addEventListener("pointercancel", end);
  canvas.addEventListener("dblclick", () => { az = AZ0; el = EL0; draw(); });
  canvas.addEventListener("keydown", e => {
    const step = 0.08;
    if (e.key === "ArrowLeft") az -= step;
    else if (e.key === "ArrowRight") az += step;
    else if (e.key === "ArrowUp") el = clampEl(el + step);
    else if (e.key === "ArrowDown") el = clampEl(el - step);
    else return;
    e.preventDefault();
    draw();
  });

  const spin = document.getElementById("spin");
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  function tick() {
    if (!auto) return;
    az += 0.006;
    draw();
    raf = requestAnimationFrame(tick);
  }
  if (spin) {
    spin.addEventListener("click", () => {
      auto = !auto;
      spin.setAttribute("aria-pressed", String(auto));
      if (auto && reduce) {
        az += 0.15;
        draw();
        auto = false;
        spin.setAttribute("aria-pressed", "false");
      } else if (auto) {
        tick();
      } else {
        cancelAnimationFrame(raf);
      }
    });
  }
  window.addEventListener("resize", draw);
  draw();
})();
"##;

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir(tag: &str) -> PathBuf {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("pu-viz-{}-{stamp}-{tag}", std::process::id()))
    }

    fn non_finite_token(svg: &str) -> Option<&str> {
        // Numbers in the output are decimal literals; words such as
        // "inflation" are not numbers. A bare "inf"/"NaN" token parses as a
        // non-finite float and is caught here.
        for token in svg.split(|c: char| {
            matches!(
                c,
                '"' | ',' | ' ' | '<' | '>' | '=' | '/' | ':' | ';' | '(' | ')'
            )
        }) {
            let t = token.trim();
            if t.is_empty() {
                continue;
            }
            if let Ok(v) = t.parse::<f64>() {
                // Rust also parses the English word "infinity"; only flag
                // tokens that could come from formatting a float.
                let has_digit = t.chars().any(|c| c.is_ascii_digit());
                let explicit = matches!(t, "inf" | "-inf" | "NaN" | "-NaN");
                if !v.is_finite() && (has_digit || explicit) {
                    return Some(t);
                }
            }
        }
        None
    }

    #[test]
    fn curation_is_partial_and_documented() {
        let mut retired = 0;
        for t in all_theories() {
            if verdict::retire(&t).is_some() {
                retired += 1;
            }
        }
        assert_eq!(retired, 82, "update the docs if curation changes");
        assert_eq!(THEORY_COUNT - retired, 918);
    }

    #[test]
    fn every_scene_is_unique() {
        let mut sigs = HashSet::new();
        for t in all_theories() {
            if verdict::retire(&t).is_some() {
                continue;
            }
            let sig = templates::scene_for(&t).signature();
            assert!(sigs.insert(sig), "duplicate scene for #{}", t.id);
        }
        assert_eq!(sigs.len(), 918);
    }

    fn encoded_kinds(page: &str) -> (usize, usize, usize) {
        let marker = "<script id=\"scene-data\" type=\"text/plain\">\n";
        let start = page.find(marker).expect("data block") + marker.len();
        let end = start + page[start..].find("</script>").expect("data end");
        let (mut p, mut l, mut q) = (0, 0, 0);
        for line in page[start..end].lines().filter(|l| !l.trim().is_empty()) {
            let fields: Vec<&str> = line.split(' ').collect();
            match fields[0] {
                "p" => {
                    assert_eq!(fields.len(), 9);
                    p += 1;
                }
                "l" => {
                    assert_eq!(fields.len(), 12);
                    l += 1;
                }
                "q" => {
                    assert_eq!(fields.len(), 17);
                    q += 1;
                }
                other => panic!("unknown primitive {other}"),
            }
            for field in &fields[1..] {
                field.parse::<f32>().expect("numeric field");
            }
        }
        (p, l, q)
    }

    #[test]
    fn full_generation_is_complete_valid_and_linked() {
        let dir = temp_dir("full");
        let stats = generate(&dir).unwrap();
        assert_eq!(stats.generated, 918);
        assert_eq!(stats.kept, 918);
        assert_eq!(stats.retired, 82);

        let files = fs::read_dir(dir.join("h")).unwrap().count();
        assert_eq!(files, 918);
        assert!(dir.join("assets/viewer.css").exists());
        assert!(dir.join("assets/viewer.js").exists());
        let viewers = fs::read_dir(&dir)
            .unwrap()
            .filter(|e| {
                e.as_ref()
                    .unwrap()
                    .file_name()
                    .to_string_lossy()
                    .starts_with("view-")
            })
            .count();
        assert_eq!(viewers, 918);

        for t in all_theories() {
            let path = dir.join("h").join(format!("{:04}.svg", t.id));
            let viewer = dir.join(format!("view-{:04}.html", t.id));
            if verdict::retire(&t).is_some() {
                assert!(!path.exists(), "retired #{} was drawn", t.id);
                assert!(!viewer.exists(), "retired #{} has a viewer", t.id);
                continue;
            }
            let svg = fs::read_to_string(&path).unwrap();
            assert!(svg.starts_with("<svg"), "#{}", t.id);
            assert!(svg.trim_end().ends_with("</svg>"), "#{}", t.id);
            assert_eq!(non_finite_token(&svg), None, "#{}", t.id);
            assert!(svg.contains(&format!("#{:04}", t.id)), "#{}", t.id);

            let page = fs::read_to_string(&viewer).unwrap();
            assert!(page.contains("<canvas id=\"view\""), "#{}", t.id);
            assert!(
                page.contains("<script src=\"assets/viewer.js\" defer>"),
                "#{}",
                t.id
            );
            let scene = templates::scene_for(&t);
            assert_eq!(encoded_kinds(&page), scene.kind_counts(), "#{}", t.id);
        }

        let page = fs::read_to_string(dir.join("index.html")).unwrap();
        let mut img_links = 0;
        for chunk in page.split("src=\"h/").skip(1) {
            let name = &chunk[..chunk.find('"').unwrap()];
            assert!(dir.join("h").join(name).exists(), "broken {name}");
            img_links += 1;
        }
        assert_eq!(img_links, 918);
        let mut viewer_links = 0;
        for chunk in page.split("href=\"view-").skip(1) {
            let name = format!("view-{}", &chunk[..chunk.find('"').unwrap()]);
            assert!(dir.join(&name).exists(), "broken {name}");
            viewer_links += 1;
        }
        assert_eq!(viewer_links, 918);
        assert!(page.contains("Why entries are retired"));
        for rule in verdict::RETIREMENTS {
            assert!(page.contains(rule.grounds.label()));
        }

        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn generation_is_deterministic() {
        let a = temp_dir("det-a");
        let b = temp_dir("det-b");
        generate_n(&a, Some(5)).unwrap();
        generate_n(&b, Some(5)).unwrap();
        assert_eq!(
            fs::read(a.join("index.html")).unwrap(),
            fs::read(b.join("index.html")).unwrap()
        );
        assert_eq!(
            fs::read(a.join("map.svg")).unwrap(),
            fs::read(b.join("map.svg")).unwrap()
        );
        let kept: Vec<u16> = all_theories()
            .filter(|t| verdict::retire(t).is_none())
            .map(|t| t.id)
            .take(5)
            .collect();
        for id in kept {
            for name in [format!("h/{id:04}.svg"), format!("view-{id:04}.html")] {
                assert_eq!(
                    fs::read(a.join(&name)).unwrap(),
                    fs::read(b.join(&name)).unwrap(),
                    "{name}"
                );
            }
        }
        fs::remove_dir_all(a).unwrap();
        fs::remove_dir_all(b).unwrap();
    }
}
