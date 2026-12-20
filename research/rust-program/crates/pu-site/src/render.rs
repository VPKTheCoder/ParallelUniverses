//! HTML rendering. Every page is generated from the Rust catalog so the site
//! cannot drift from the program's data.

use core::fmt::Write as _;

use pu_core::catalog::{FAMILIES, PROBE_CHANNELS, all_theories};
use pu_core::score::{Triage, score, triage};
use pu_core::theory::{FAMILY_COUNT, PROBE_COUNT, THEORY_COUNT};

use crate::content::{GENERAL, NOTES, REFERENCES, Reference, STATUS, STATUS_NOTE};

/// HTML-escape text. The catalog strings are trusted but this keeps the
/// generator correct for any future content.
pub fn escape(s: &str) -> String {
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

/// Lowercase ASCII slug: letters and digits kept, everything else becomes a
/// single hyphen. Family names are unique, so the slugs are too (tested).
pub fn slug(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut last_dash = true;
    for c in s.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
            last_dash = false;
        } else if !last_dash {
            out.push('-');
            last_dash = true;
        }
    }
    while out.ends_with('-') {
        out.pop();
    }
    out
}

fn family_file(i: usize) -> String {
    format!("family-{}.html", slug(FAMILIES[i].name))
}

fn family_href(root: &str, i: usize) -> String {
    format!("{root}{}", family_file(i))
}

fn tag_class(domain: &str) -> &'static str {
    match domain {
        "extra dimensions" | "early universe" => "tag-blue",
        "multiverse" | "particle cosmology" => "tag-amber",
        "quantum foundations" | "quantum cosmology" => "tag-green",
        "hidden sectors" => "tag-rose",
        _ => "tag-plain",
    }
}

fn probe_class(probe: u8) -> &'static str {
    match probe {
        0 => "tag-blue",
        1 => "tag-amber",
        2 => "tag-green",
        3 => "tag-rose",
        _ => "tag-plain",
    }
}

fn badge_class(t: Triage) -> &'static str {
    match t {
        Triage::Priority => "badge-a",
        Triage::Promising => "badge-b",
        Triage::Watch => "badge-c",
        Triage::Park => "badge-d",
    }
}

fn first_sentence(s: &str) -> &str {
    match s.find(". ") {
        Some(i) => &s[..=i],
        None => s,
    }
}

fn nav(root: &str, active: &str) -> String {
    let current = |key: &str| {
        if key == active {
            " aria-current=\"page\""
        } else {
            ""
        }
    };
    format!(
        "<nav aria-label=\"Primary\">
          <a href=\"{root}index.html\"{}>Families</a>
          <a href=\"{root}catalog.html\"{}>Catalog</a>
          <a href=\"{root}method.html\"{}>Method</a>
          <a href=\"{root}lab.html\"{}>Lab</a>
          <a href=\"{root}atlas.html\"{}>Atlas</a>
        </nav>",
        current("families"),
        current("catalog"),
        current("method"),
        current("lab"),
        current("atlas"),
    )
}

fn shell(root: &str, title: &str, description: &str, active: &str, body: &str) -> String {
    format!(
        "<!doctype html>
<html lang=\"en\">
<head>
<meta charset=\"utf-8\">
<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">
<title>{title} · Parallel Universes</title>
<meta name=\"description\" content=\"{description}\">
<script>document.documentElement.classList.add('js')</script>
<link rel=\"stylesheet\" href=\"{root}assets/style.css\">
<script defer src=\"{root}assets/app.js\"></script>
</head>
<body>
<a class=\"skip\" href=\"#main\">Skip to content</a>
<header class=\"topbar\">
  <div class=\"wrap topbar-inner\">
    <a class=\"brand\" href=\"{root}index.html\"><span class=\"brand-mark\" aria-hidden=\"true\"></span>Parallel Universes</a>
    {nav}
  </div>
</header>
<main id=\"main\">
{body}
</main>
<footer class=\"footer\">
  <div class=\"wrap footer-inner\">
    <p>Parallel Universes research program · Rust workspace <code>research/rust-program</code></p>
    <p class=\"muted\">Hypotheses are a structured catalog with heuristic weights, not evidence.</p>
  </div>
</footer>
</body>
</html>
",
        title = escape(title),
        description = escape(description),
        nav = nav(root, active),
    )
}

fn refs_for(family: u8) -> impl Iterator<Item = &'static Reference> {
    REFERENCES.iter().filter(move |r| r.family == family)
}

fn render_refs<'a>(refs: impl Iterator<Item = &'a Reference>) -> String {
    let mut out = String::from("<ol class=\"ref-list\">");
    for r in refs {
        writeln!(
            out,
            "<li><span class=\"ref-authors\">{}</span> (<span class=\"ref-year\">{}</span>). <span class=\"ref-title\">{}</span> <span class=\"ref-source\">{}</span> <a class=\"ref-link\" href=\"{}\">source</a></li>",
            escape(r.authors),
            r.year,
            escape(r.title),
            escape(r.source),
            escape(r.url),
        )
        .expect("writing to a String cannot fail");
    }
    out.push_str("</ol>");
    out
}

/// The landing page: hero, 25 family cards, and the honesty panel.
pub fn index() -> String {
    let mut cards = String::new();
    for (i, fam) in FAMILIES.iter().enumerate() {
        let note = NOTES[i];
        writeln!(
            cards,
            "<a class=\"family-card reveal\" href=\"{}\">
  <span class=\"card-top\"><span class=\"family-num\">{:02}</span><span class=\"tag {}\">{}</span></span>
  <h3>{}</h3>
  <p>{}</p>
  <span class=\"card-foot\"><span class=\"tag {}\">{}</span><span>40 hypotheses</span><span class=\"mono\">prior {:.2}</span></span>
</a>",
            family_href("", i),
            i + 1,
            tag_class(fam.domain),
            escape(fam.domain),
            escape(fam.name),
            escape(first_sentence(note)),
            STATUS[i].tag,
            STATUS[i].label,
            fam.prior,
        )
        .expect("writing to a String cannot fail");
    }

    let body = format!(
        "<section class=\"hero\">
  <div class=\"wrap hero-grid\">
    <div class=\"hero-copy\">
      <p class=\"eyebrow\">Rust research program · catalog edition</p>
      <h1>One thousand ways the universe could be larger than it looks.</h1>
      <p class=\"lede\">A structured catalog of {families} parallel-universe research families, each refined into eight variants and crossed with five probe channels. Generated from the Rust catalog; every citation verified against arXiv, Crossref or OpenAlex.</p>
      <div class=\"hero-actions\">
        <a class=\"button\" href=\"catalog.html\">Browse all {theories} hypotheses</a>
        <a class=\"button button-quiet\" href=\"method.html\">How scoring works</a>
      </div>
    </div>
    <aside class=\"hero-aside reveal\">
      <p class=\"aside-kicker\">The shape of the catalog</p>
      <dl class=\"stat-grid\">
        <div><dt>Families</dt><dd>{families}</dd></div>
        <div><dt>Variants each</dt><dd>8</dd></div>
        <div><dt>Probe channels</dt><dd>{probes}</dd></div>
        <div><dt>Hypotheses</dt><dd>{theories}</dd></div>
      </dl>
      <p class=\"aside-note\">Every family is a real research direction; every variant is a model refinement inside it; every probe asks what signature it would leave.</p>
    </aside>
  </div>
</section>

<section class=\"section\">
  <div class=\"wrap\">
    <div class=\"section-head\">
      <h2>Twenty-five families</h2>
      <p>From warped branes to many-worlds, from eternal inflation to objective collapse. Each page lists its eight variants, five probes, forty hypotheses and the papers behind it.</p>
    </div>
    <div class=\"family-grid\">{cards}</div>
  </div>
</section>

<section class=\"section\">
  <div class=\"wrap\">
    <div class=\"callout reveal\">
      <p class=\"callout-kicker\">What this is not</p>
      <p>No claim of detection. The priors, testability and cost weights are declared heuristics for ordering work; they are not measurements. A high score means <em>worth looking at first</em>, not <em>likely true</em>.</p>
      <p><a href=\"method.html\">Read the method</a></p>
    </div>
  </div>
</section>",
        families = FAMILIES.len(),
        probes = PROBE_COUNT,
        theories = THEORY_COUNT,
    );
    shell(
        "",
        "Parallel Universes",
        "A structured catalog of 1000 multiverse hypotheses in 25 research families.",
        "families",
        &body,
    )
}

/// One family page: the note, its 40 hypotheses, and its references.
pub fn family(i: usize) -> String {
    let fam = &FAMILIES[i];
    let mut rows = String::new();
    for t in all_theories().filter(|t| t.family as usize == i) {
        let s = score(&t);
        let tri = triage(s);
        writeln!(
            rows,
            "<tr class=\"theory-row\" id=\"t-{:04}\" data-family=\"{i}\" data-probe=\"{}\">
  <td class=\"mono\">#{:04}</td>
  <td>{}</td>
  <td><span class=\"tag {}\">{}</span></td>
  <td>{}</td>
  <td class=\"num\">{:.3}</td>
  <td><span class=\"badge {}\" title=\"{}\">{}</span></td>
</tr>",
            t.id,
            t.probe,
            t.id,
            escape(t.variant_name()),
            probe_class(t.probe),
            escape(t.channel()),
            escape(t.prediction()),
            s,
            badge_class(tri),
            tri.label(),
            tri.short(),
        )
        .expect("writing to a String cannot fail");
    }

    let prev = if i > 0 {
        format!(
            "<a class=\"pager-prev\" href=\"{}\"><span>Previous family</span>{}</a>",
            family_href("", i - 1),
            escape(FAMILIES[i - 1].name)
        )
    } else {
        String::from("<span></span>")
    };
    let next = if i + 1 < FAMILY_COUNT {
        format!(
            "<a class=\"pager-next\" href=\"{}\"><span>Next family</span>{}</a>",
            family_href("", i + 1),
            escape(FAMILIES[i + 1].name)
        )
    } else {
        String::from("<span></span>")
    };

    let body = format!(
        "<header class=\"page-head\">
  <div class=\"wrap\">
    <a class=\"back\" href=\"index.html\">All families</a>
    <div class=\"page-head-meta\"><span class=\"tag {tag}\">{domain}</span><span class=\"mono muted\">family {num:02} / {total:02}</span></div>
    <h1>{name}</h1>
    <p class=\"lede\">{note}</p>
    <dl class=\"facts\">
      <div><dt>Hypotheses</dt><dd>40</dd></div>
      <div><dt>Prior</dt><dd>{prior:.2}</dd></div>
      <div><dt>Domain</dt><dd>{domain}</dd></div>
      <div><dt>Status</dt><dd><span class=\"tag {status_tag}\">{status}</span></dd></div>
      <div><dt>References</dt><dd>{nrefs}</dd></div>
    </dl>
    <p class=\"muted\">{status_note}</p>
  </div>
</header>

<section class=\"section\">
  <div class=\"wrap\">
    <div class=\"section-head\">
      <h2>The forty hypotheses</h2>
      <p>Eight variants crossed with five probe channels. Score is the heuristic triage value; the letter is its bucket.</p>
    </div>
    <div class=\"table-scroll\">
      <table class=\"matrix\">
        <thead><tr><th>ID</th><th>Variant</th><th>Probe</th><th>Prediction</th><th class=\"num\">Score</th><th>Triage</th></tr></thead>
        <tbody>{rows}</tbody>
      </table>
    </div>
  </div>
</section>

<section class=\"section\">
  <div class=\"wrap\">
    <div class=\"section-head\">
      <h2>References</h2>
      <p>Metadata checked against arXiv, Crossref or OpenAlex on 2026-12-17. Links go to the arXiv abstract or the publisher DOI.</p>
    </div>
    {refs}
  </div>
</section>

<nav class=\"wrap pager\" aria-label=\"Family pagination\">{prev}{next}</nav>",
        tag = tag_class(fam.domain),
        domain = escape(fam.domain),
        status_tag = STATUS[i].tag,
        status = STATUS[i].label,
        status_note = STATUS_NOTE,
        num = i + 1,
        total = FAMILY_COUNT,
        name = escape(fam.name),
        note = escape(NOTES[i]),
        prior = fam.prior,
        nrefs = refs_for(i as u8).count(),
        rows = rows,
        refs = render_refs(refs_for(i as u8)),
    );
    shell("", fam.name, NOTES[i], "families", &body)
}

/// All 1000 rows in one searchable table.
pub fn catalog() -> String {
    let mut rows = String::new();
    for t in all_theories() {
        let s = score(&t);
        let tri = triage(s);
        writeln!(
            rows,
            "<tr class=\"theory-row\" data-family=\"{}\" data-probe=\"{}\">
  <td class=\"mono\">#{:04}</td>
  <td><a href=\"{}#t-{:04}\">{}</a></td>
  <td>{}</td>
  <td><span class=\"tag {}\">{}</span></td>
  <td>{}</td>
  <td class=\"num\">{:.3}</td>
  <td><span class=\"badge {}\">{}</span></td>
</tr>",
            t.family,
            t.probe,
            t.id,
            family_href("", t.family as usize),
            t.id,
            escape(t.family_spec().name),
            escape(t.variant_name()),
            probe_class(t.probe),
            escape(t.channel()),
            escape(t.prediction()),
            s,
            badge_class(tri),
            tri.short(),
        )
        .expect("writing to a String cannot fail");
    }

    let mut family_options = String::new();
    for (i, fam) in FAMILIES.iter().enumerate() {
        writeln!(
            family_options,
            "<option value=\"{i}\">{}</option>",
            escape(fam.name)
        )
        .expect("writing to a String cannot fail");
    }
    let mut probe_options = String::new();
    for (i, probe) in PROBE_CHANNELS.iter().enumerate() {
        writeln!(
            probe_options,
            "<option value=\"{i}\">{}</option>",
            escape(probe)
        )
        .expect("writing to a String cannot fail");
    }

    let body = format!(
        "<header class=\"page-head compact\">
  <div class=\"wrap\">
    <p class=\"eyebrow\">Complete catalog</p>
    <h1>One thousand hypotheses</h1>
    <p class=\"lede\">Every family, variant and probe in one table. Filter by family or channel, or search the text. The id is the stable index used by the Rust program.</p>
  </div>
</header>

<section class=\"section tight\">
  <div class=\"wrap\">
    <div class=\"controls\">
      <label class=\"field field-search\"><span>Search</span><input id=\"q\" type=\"search\" placeholder=\"Family, variant, prediction…\" autocomplete=\"off\"></label>
      <label class=\"field\"><span>Family</span><select id=\"family\"><option value=\"\">All families</option>{family_options}</select></label>
      <label class=\"field\"><span>Probe</span><select id=\"probe\"><option value=\"\">All channels</option>{probe_options}</select></label>
      <p class=\"count\" id=\"count\" aria-live=\"polite\">{theories} shown</p>
    </div>
    <div class=\"table-scroll\">
      <table class=\"catalog-table\" id=\"catalog\">
        <thead><tr><th>ID</th><th>Family</th><th>Variant</th><th>Probe</th><th>Prediction</th><th class=\"num\">Score</th><th>Triage</th></tr></thead>
        <tbody>{rows}</tbody>
      </table>
    </div>
  </div>
</section>",
        theories = THEORY_COUNT,
    );
    shell(
        "",
        "Catalog",
        "All 1000 parallel-universe hypotheses in the structured catalog.",
        "catalog",
        &body,
    )
}

/// Method page: construction, scoring, limits, and general reading.
pub fn method() -> String {
    let body = format!(
        "<header class=\"page-head\">
  <div class=\"wrap\">
    <p class=\"eyebrow\">Method</p>
    <h1>How the catalog is built and scored.</h1>
    <p class=\"lede\">The catalog is a structured hypothesis space, not a list of independent discoveries. Its numbers order work; they do not measure truth.</p>
  </div>
</header>

<section class=\"section\">
  <div class=\"wrap prose\">
    <h2>Construction</h2>
    <p>Every entry is a triple <code>(family, variant, probe)</code> with the stable id</p>
    <pre><code>id = family × 40 + variant × 5 + probe</code></pre>
    <p>There are 25 families, 8 variants per family and 5 probe channels, so the catalog contains exactly 1000 unique triples. Families are research frameworks such as RS1 branes, DGP, eternal inflation or many-worlds. Variants are model refinements inside a family, ordered from canonical to more speculative. Probes ask what signature the variant would leave in gravitational, cosmological, quantum, particle or tabletop measurements.</p>

    <h2>Scoring</h2>
    <p>The triage score is a declared heuristic:</p>
    <pre><code>score = prior × testability × (1 + information gain) ÷ cost tier</code></pre>
    <p>The family prior is a subjective plausibility weight; it decays four percent per variant index. Testability and cost depend only on the probe channel. Buckets are <span class=\"badge badge-a\">A</span> priority at 0.40 and above, <span class=\"badge badge-b\">B</span> promising at 0.25, <span class=\"badge badge-c\">C</span> watch at 0.12, and <span class=\"badge badge-d\">D</span> otherwise. None of these numbers is measured, and changing the thresholds does not change the ranking.</p>

    <h2>What the catalog is not</h2>
    <p>It is not evidence for any multiverse model. The probe phrases sometimes name a theoretical target rather than a direct observable, which is itself information about how testable a hypothesis is. Overlapping families (Everett versus decoherence, bubble nucleation versus vacuum decay) represent different explanatory commitments, not duplicate entries. An independent adversarial review is kept with the program in <code>docs/CATALOG-REVIEW.md</code>.</p>

    <h2>Coordination and memory</h2>
    <p>The Rust coordinator runs logical research tasks through fixed-capacity queues with admission control: 100 tasks by default, 1000 with the whole catalog, and real CPU concurrency set by the worker count. A full 1000-task run peaks at 33,607 bytes of heap (measured with a counting allocator), excluding worker stacks, and streams its results to a 24-byte-per-record binary file. The site you are reading is generated from the same catalog data.</p>

    <h2>A test you can run</h2>
    <p>The program also ships <code>pu lab</code>, a pre-registered identifiability test of the screened transfer <code>T(k) = exp(-sqrt(k² + m²) z)</code>. It freezes its plan and a data fingerprint before fitting, uses a permutation null instead of a Gaussian approximation, profiles both parameters, and measures injection-recovery power. Real measurements enter as a <code>k, ratio, sigma</code> CSV; the included dataset is synthetic and no detection is claimed. Details live in <code>docs/LAB.md</code>.</p>

    <h2>Regenerating</h2>
    <pre><code>cargo test --workspace
cargo run --release -p pu-cli -- site --out site
cargo run --release -p pu-cli -- verify</code></pre>

    <h2>Further reading</h2>
    {general_refs}
  </div>
</section>",
        general_refs = render_refs(refs_for(GENERAL)),
    );
    shell(
        "",
        "Method",
        "How the 1000-hypothesis catalog is constructed, scored and kept honest.",
        "method",
        &body,
    )
}

/// The lab page: what has been tested and what has not.
pub fn lab() -> String {
    let body = String::from(
        r#"<header class="page-head">
  <div class="wrap">
    <p class="eyebrow">The lab</p>
    <h1>Tests that can meet real data.</h1>
    <p class="lede">Every analysis is deterministic and seeded, every claim has a decision rule, and the one real dataset is reported with its caveats.</p>
  </div>
</header>

<section class="section">
  <div class="wrap prose">
    <h2>The pre-registered transfer test</h2>
    <p>The parent model predicts a screened transverse transfer <code>T(k;m,z) = exp(-sqrt(k^2+m^2) z)</code>. The test freezes a plan before fitting: model, search box, k samples, null, statistic, decision rule, power criterion and a fingerprint of the exact data. It then fits <code>(m,z)</code>, runs a residual-permutation null, profiles both parameters, and measures injection-recovery power.</p>
    <pre><code>cargo run --release -p pu-cli -- lab</code></pre>
    <p>On the synthetic benchmark: <code>m = 3.0009</code>, <code>z = 0.3008</code> (truth 3, 0.3), permutation <code>p = 0.002</code>, Fisher correlation <code>-0.751</code> and condition number <code>2648</code>. The data are generated from the model, so this is a pipeline check, not a detection.</p>

    <h2>A real commitment, not a fingerprint</h2>
    <p>The pre-registration block is hashed with SHA-256 (implemented from FIPS 180-4 in Rust, with the round constants derived from the cube roots of the primes rather than copied). It detects any drift in the plan or data identity. It is still not a trusted timestamp: that requires a separate party and custody.</p>

    <h2>Real data</h2>
    <p>The only real-data analysis uses the published Fourier-Bessel table of Lee et al. (Phys. Rev. Lett. 124, 101101 (2020)): 66 signed Yukawa amplitudes with uncertainties. The null is consistent with zero (<code>chi2/dof = 1.05</code>); the nominal <code>3.1 sigma</code> weighted mean is <em>not</em> a discovery because the 66 amplitudes are correlated outputs of one experiment.</p>
    <pre><code>cargo run --release -p pu-cli -- lab --experiment yukawa</code></pre>

    <h2>An independent calculation</h2>
    <p>The CSL force-noise cross-check reproduces all five published sphere anchors of a public benchmark (maximum deviation 8.66%, agreement with its reference values better than 1e-9). It is a reproduction of someone else's numbers, not a new bound.</p>
    <pre><code>cargo run --release -p pu-cli -- lab --experiment csl</code></pre>

    <h2>Read more</h2>
    <ul>
      <li><a href="../docs/LAB.md">docs/LAB.md</a> - the full protocol and limits</li>
      <li><a href="../paper/DATA-SOURCES.md">Data sources</a> - every dataset found on the web, with provenance</li>
      <li><a href="../paper/latex/PAPER.pdf">The paper</a> - formal statement and proofs</li>
    </ul>
  </div>
</section>"#,
    );
    shell(
        "",
        "Lab",
        "Pre-registered tests, real-data analyses and independent cross-checks.",
        "lab",
        &body,
    )
}

/// The atlas page: the 3D visualization system.
pub fn atlas() -> String {
    let body = String::from(
        r#"<header class="page-head">
  <div class="wrap">
    <p class="eyebrow">The atlas</p>
    <h1>One thousand hypotheses, drawn in three dimensions.</h1>
    <p class="lede">918 surviving hypotheses, each with a unique 3D scene, a static SVG and a rotatable viewer. The drawings are schematic: they show the shape of a hypothesis, not a numerical solution.</p>
  </div>
</header>

<section class="section">
  <div class="wrap prose">
    <h2>Open it</h2>
    <ul>
      <li><a href="../viz/index.html">The gallery</a> - filter by family or probe, search, sort by frontier.</li>
      <li><a href="../viz/map.svg">The 3D map</a> - 25 family anchors with their members.</li>
      <li><a href="../viz/view-0000.html">Example viewer</a> - drag, arrow keys, auto-rotate.</li>
    </ul>

    <h2>What is drawn</h2>
    <p>Each family has its own visual grammar: brane grids, bubble lattices, branching trees, potential surfaces, conformal hourglasses. The variant index changes the parameters and the probe channel adds a distinct overlay: mode rings, expansion arrows, an interference trace, particle tracks or a detector ring.</p>

    <h2>What was retired</h2>
    <p>82 of the 1000 entries are retired on four documented grounds: incoherent (an undefined model or category error), non-observable (nothing measurable could report it), excluded (the specific model is ruled out), or framework mismatch (the variant belongs elsewhere). Retirement is a curation judgment, not proof that a framework is false; merely speculative entries stay.</p>

    <h2>How it is verified</h2>
    <p>The generator is Rust with no dependencies. All 918 scenes have distinct geometry signatures, every SVG is well formed with finite coordinates, every viewer's encoded primitives round-trip, and two generations are byte-identical.</p>

    <p><a href="../docs/VISUALIZATION.md">docs/VISUALIZATION.md</a></p>
  </div>
</section>"#,
    );
    shell(
        "",
        "Atlas",
        "A 3D visual atlas of the 918 surviving parallel-universe hypotheses.",
        "atlas",
        &body,
    )
}
