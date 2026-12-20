#![forbid(unsafe_code)]
//! `pu-site`: generates the static research site from the same catalog the
//! coordinator uses.
//!
//! Nothing on the site is hand-copied: the 1000 hypotheses come from
//! `pu_core::catalog`, the family notes and reference table are validated
//! here, and the output is deterministic. `generate` writes 28 pages plus two
//! assets; the tests check every internal link and anchor, the per-family
//! counts, and byte-for-byte determinism.

pub mod content;
pub mod render;

use std::fs;
use std::io;
use std::path::Path;

use pu_core::catalog::FAMILIES;
use pu_core::theory::{FAMILY_COUNT, THEORY_COUNT};

use content::{GENERAL, NOTES, REFERENCES};

pub const CSS: &str = include_str!("../assets/style.css");
pub const JS: &str = include_str!("../assets/app.js");

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SiteStats {
    pub pages: usize,
    pub families: usize,
    pub theories: usize,
    pub references: usize,
}

/// Check the site's data invariants without touching the filesystem.
pub fn validate() -> Result<(), String> {
    if NOTES.len() != FAMILY_COUNT {
        return Err(format!(
            "{} family notes for {FAMILY_COUNT} families",
            NOTES.len()
        ));
    }
    let mut slugs = std::collections::HashSet::new();
    for (i, fam) in FAMILIES.iter().enumerate() {
        if !slugs.insert(render::slug(fam.name)) {
            return Err(format!("duplicate page slug for family {i} ({})", fam.name));
        }
        if !REFERENCES.iter().any(|r| r.family == i as u8) {
            return Err(format!("family {i} ({}) has no reference", fam.name));
        }
        if NOTES[i].trim().is_empty() {
            return Err(format!("family {i} ({}) has an empty note", fam.name));
        }
    }

    let mut seen = std::collections::HashSet::new();
    for r in REFERENCES {
        if r.family != GENERAL && r.family as usize >= FAMILY_COUNT {
            return Err(format!("reference family {} out of range", r.family));
        }
        if !r.url.starts_with("https://") {
            return Err(format!("non-https reference url: {}", r.url));
        }
        if r.url.chars().any(char::is_whitespace) || r.url.contains('"') {
            return Err(format!("malformed reference url: {}", r.url));
        }
        if !seen.insert((r.family, r.url)) {
            return Err(format!("duplicate reference: {}", r.url));
        }
        if r.title.trim().is_empty() || r.authors.trim().is_empty() || r.source.trim().is_empty() {
            return Err(format!("incomplete reference metadata: {}", r.title));
        }
        if !(1900..=2100).contains(&r.year) {
            return Err(format!(
                "implausible reference year {}: {}",
                r.year, r.title
            ));
        }
    }
    if !REFERENCES.iter().any(|r| r.family == GENERAL) {
        return Err("no general reference for the method page".into());
    }
    Ok(())
}

/// Write the whole site under `out`, creating directories as needed.
pub fn generate(out: &Path) -> io::Result<SiteStats> {
    validate().map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

    fs::create_dir_all(out.join("assets"))?;

    fs::write(out.join("index.html"), render::index())?;
    fs::write(out.join("catalog.html"), render::catalog())?;
    fs::write(out.join("method.html"), render::method())?;
    fs::write(out.join("lab.html"), render::lab())?;
    fs::write(out.join("atlas.html"), render::atlas())?;

    for (i, fam) in FAMILIES.iter().enumerate() {
        let name = format!("family-{}.html", render::slug(fam.name));
        fs::write(out.join(name), render::family(i))?;
    }

    fs::write(out.join("assets").join("style.css"), CSS)?;
    fs::write(out.join("assets").join("app.js"), JS)?;

    Ok(SiteStats {
        pages: 5 + FAMILY_COUNT,
        families: FAMILY_COUNT,
        theories: THEORY_COUNT,
        references: REFERENCES.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::path::{Path, PathBuf};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir(tag: &str) -> PathBuf {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("pu-site-{}-{stamp}-{tag}", std::process::id()))
    }

    fn collect_files(root: &Path, out: &mut Vec<PathBuf>) {
        for entry in fs::read_dir(root).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                collect_files(&path, out);
            } else {
                out.push(path);
            }
        }
    }

    /// Every `href="..."` and `src="..."` value in the document.
    fn links(html: &str) -> Vec<&str> {
        let mut out = Vec::new();
        for attr in ["href=\"", "src=\""] {
            let mut rest = html;
            while let Some(pos) = rest.find(attr) {
                let after = &rest[pos + attr.len()..];
                match after.find('"') {
                    Some(end) => {
                        out.push(&after[..end]);
                        rest = &after[end..];
                    }
                    None => break,
                }
            }
        }
        out
    }

    #[test]
    fn escapes_and_slugs() {
        assert_eq!(render::escape("<&\"'>"), "&lt;&amp;&quot;&#39;&gt;");
        assert_eq!(render::slug("RS1 warped brane"), "rs1-warped-brane");
        assert_eq!(
            render::slug("Decoherence and quantum Darwinism"),
            "decoherence-and-quantum-darwinism"
        );
        assert_eq!(render::slug("--a  b--"), "a-b");
    }

    #[test]
    fn content_validates_and_covers_every_family() {
        validate().unwrap();
        for i in 0..FAMILY_COUNT {
            assert!(
                REFERENCES.iter().any(|r| r.family == i as u8),
                "family {i} uncovered"
            );
        }
        assert!(REFERENCES.iter().any(|r| r.family == GENERAL));
    }

    #[test]
    fn generated_site_is_consistent_and_deterministic() {
        validate().unwrap();
        let a = temp_dir("a");
        let b = temp_dir("b");
        let stats = generate(&a).unwrap();
        generate(&b).unwrap();
        assert_eq!(stats.families, 25);
        assert_eq!(stats.theories, 1000);
        assert_eq!(stats.pages, 30);

        let root = fs::canonicalize(&a).unwrap();
        let mut files = Vec::new();
        collect_files(&a, &mut files);
        assert_eq!(files.len(), 5 + FAMILY_COUNT + 2, "pages plus two assets");

        let mut all_ids = HashSet::new();
        let mut catalog_rows = 0usize;

        for file in &files {
            let bytes = fs::read(file).unwrap();
            let rel = file.strip_prefix(&a).unwrap();
            if file.extension().and_then(|e| e.to_str()) != Some("html") {
                assert!(!bytes.is_empty(), "empty asset {}", rel.display());
                continue;
            }
            let html = String::from_utf8(bytes).unwrap();
            assert!(html.starts_with("<!doctype html>"), "{}", rel.display());
            assert!(html.trim_end().ends_with("</html>"), "{}", rel.display());

            for link in links(&html) {
                assert!(!link.starts_with("http://"), "insecure link {link}");
                // Links to sibling artifacts (../viz, ../paper, ../docs) are
                // relative to the real workspace layout, which a temp-dir
                // generation does not have; they are checked in the workspace.
                if link.starts_with("https://")
                    || link.starts_with("mailto:")
                    || link.starts_with('#')
                    || link.starts_with("../")
                {
                    continue;
                }
                let (file_part, anchor) = match link.split_once('#') {
                    Some((f, a)) => (f, Some(a)),
                    None => (link, None),
                };
                let target = file.parent().unwrap().join(file_part);
                let target = fs::canonicalize(&target)
                    .unwrap_or_else(|_| panic!("broken link {link} in {}", rel.display()));
                assert!(target.starts_with(&root), "link escapes site: {link}");
                if let Some(anchor) = anchor {
                    let target_html = fs::read_to_string(&target).unwrap();
                    assert!(
                        target_html.contains(&format!("id=\"{anchor}\"")),
                        "missing anchor #{anchor} in {} (linked from {})",
                        target.display(),
                        rel.display()
                    );
                }
            }

            if rel.to_string_lossy().starts_with("family-") {
                let ids: Vec<u16> = html
                    .match_indices("id=\"t-")
                    .map(|(pos, _)| html[pos + 6..pos + 10].parse().unwrap())
                    .collect();
                assert_eq!(ids.len(), 40, "{} should list 40 hypotheses", rel.display());
                for id in ids {
                    assert!(all_ids.insert(id), "duplicate hypothesis id {id}");
                }
            }
            if rel == Path::new("catalog.html") {
                catalog_rows = html.matches("class=\"theory-row\"").count();
            }
        }

        assert_eq!(catalog_rows, 1000);
        assert_eq!(all_ids.len(), 1000);
        assert!(all_ids.iter().all(|id| *id < 1000));

        // Determinism: every file must be byte-identical across runs.
        let mut files_b = Vec::new();
        collect_files(&b, &mut files_b);
        assert_eq!(files.len(), files_b.len());
        for file in &files {
            let rel = file.strip_prefix(&a).unwrap();
            assert_eq!(
                fs::read(file).unwrap(),
                fs::read(b.join(rel)).unwrap(),
                "{} differs between runs",
                rel.display()
            );
        }

        fs::remove_dir_all(&a).unwrap();
        fs::remove_dir_all(&b).unwrap();
    }
}
