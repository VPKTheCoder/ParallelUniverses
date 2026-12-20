//! End-to-end smoke tests for the `pu` binary.

use std::process::Command;

fn pu() -> Command {
    Command::new(env!("CARGO_BIN_EXE_pu"))
}

fn stdout_of(cmd: &mut Command) -> String {
    let out = cmd.output().expect("spawn pu");
    assert!(
        out.status.success(),
        "command failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).expect("utf-8 stdout")
}

#[test]
fn verify_passes() {
    let out = stdout_of(pu().arg("verify"));
    assert!(out.contains("PASS"));
    assert!(out.contains("unique descriptions    1000"));
}

#[test]
fn catalog_lists_and_filters() {
    let all = stdout_of(pu().args(["catalog", "--limit", "5"]));
    assert_eq!(all.lines().filter(|l| l.starts_with('#')).count(), 5);

    let family = stdout_of(pu().args(["catalog", "--family", "dgp"]));
    assert_eq!(family.lines().filter(|l| l.starts_with('#')).count(), 40);
    assert!(family.contains("DGP braneworld"));
}

#[test]
fn show_describes_one_hypothesis() {
    let out = stdout_of(pu().args(["show", "42"]));
    assert!(out.contains("#0042"));
    assert!(out.contains("family:"));
    assert!(out.contains("falsifier:"));
}

#[test]
fn rank_reports_bounded_run() {
    let out = stdout_of(pu().args([
        "rank",
        "--agents",
        "20",
        "--workers",
        "2",
        "--slots",
        "4",
        "--top",
        "5",
    ]));
    assert!(out.contains("tasks=20 completed=20"));
    let peak: usize = out
        .split("peak_in_flight=")
        .nth(1)
        .and_then(|s| s.split_whitespace().next())
        .and_then(|s| s.parse().ok())
        .expect("peak_in_flight in output");
    assert!(peak <= 4, "peak {peak} exceeded the 4-slot admission limit");
    assert!(out.contains("rank"));
}

#[test]
fn simulate_then_report_roundtrip() {
    let path = std::env::temp_dir().join(format!("pu-cli-{}.bin", std::process::id()));
    let path_str = path.to_string_lossy().to_string();

    let out = stdout_of(pu().args([
        "simulate",
        "--agents",
        "20",
        "--workers",
        "2",
        "--slots",
        "4",
        "--top",
        "5",
        "--out",
        &path_str,
    ]));
    assert!(out.contains("tasks=20 completed=20"));
    let len = std::fs::metadata(&path).unwrap().len();
    assert_eq!(len, 20 * 24);

    let out = stdout_of(pu().args(["report", &path_str, "--top", "5"]));
    assert!(out.contains("records=20"));
    assert!(out.contains("duplicates=0 out_of_range=0"));

    std::fs::remove_file(path).unwrap();
}

#[test]
fn memory_prints_the_budget() {
    let out = stdout_of(pu().args(["memory", "--agents", "1000"]));
    assert!(out.contains("heap total"));
    assert!(out.contains("worker stacks"));
}

#[test]
fn site_generates_the_whole_catalog() {
    let dir = std::env::temp_dir().join(format!("pu-site-cli-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let path = dir.to_string_lossy().to_string();

    let out = stdout_of(pu().args(["site", "--out", &path]));
    assert!(out.contains("site written"));
    assert!(dir.join("index.html").exists());
    assert!(dir.join("catalog.html").exists());
    assert!(dir.join("method.html").exists());
    assert!(dir.join("assets/style.css").exists());
    let families = std::fs::read_dir(&dir)
        .unwrap()
        .filter(|e| {
            e.as_ref()
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with("family-")
        })
        .count();
    assert_eq!(families, 25);

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn lab_prints_prereg_then_analysis() {
    let out = stdout_of(pu().args([
        "lab",
        "--grid",
        "coarse",
        "--perms",
        "20",
        "--injections",
        "2",
    ]));
    assert!(out.contains("PRE-REGISTERED TRANSFER TEST"));
    assert!(out.contains("Commitment"));
    assert!(out.contains("ANALYSIS"));
    assert!(out.contains("decision"));
}

#[test]
fn viz_generates_an_atlas() {
    let dir = std::env::temp_dir().join(format!("pu-viz-cli-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let path = dir.to_string_lossy().to_string();

    let out = stdout_of(pu().args(["viz", "--out", &path, "--limit", "5"]));
    assert!(out.contains("atlas written"));
    assert!(dir.join("index.html").exists());
    assert!(dir.join("map.svg").exists());
    assert_eq!(std::fs::read_dir(dir.join("h")).unwrap().count(), 5);

    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn unknown_command_fails() {
    let out = pu().arg("nonsense").output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("unknown command"));
}
