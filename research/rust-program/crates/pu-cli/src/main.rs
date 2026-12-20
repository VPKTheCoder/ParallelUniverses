//! `pu`: command-line driver for the parallel-universe research program.
//!
//! Dependency-free by design: argument parsing is hand-written and the only
//! allocations are the argument vector, the selected task list, and short
//! display strings.

use std::env;
use std::error::Error;
use std::mem::size_of;
use std::path::PathBuf;
use std::process::ExitCode;

use pu_coord::scheduler::{
    DEFAULT_AGENTS, DEFAULT_SLOTS, DEFAULT_STACK_KIB, DEFAULT_TOP_K, RunConfig, default_workers,
    run,
};
use pu_coord::sink::{SINK_BUFFER, read_results};
use pu_core::catalog::{FAMILIES, all_theories, theory};
use pu_core::memory::budget;
use pu_core::score::{TheoryResult, score, triage};
use pu_core::theory::{FAMILY_COUNT, THEORIES_PER_FAMILY, THEORY_COUNT, Theory, TheoryId};
use pu_core::topk::{Ranked, TopK};

type CliResult<T> = Result<T, Box<dyn Error>>;

fn main() -> ExitCode {
    match run_cli() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("pu: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run_cli() -> CliResult<()> {
    let argv: Vec<String> = env::args().skip(1).collect();
    let Some(cmd) = argv.first().map(String::as_str) else {
        print_help();
        return Ok(());
    };
    let args = &argv[1..];
    match cmd {
        "catalog" | "list" => catalog_cmd(args),
        "show" => show_cmd(args),
        "rank" => rank_cmd(args, false),
        "simulate" | "run" => rank_cmd(args, true),
        "report" => report_cmd(args),
        "site" => site_cmd(args),
        "lab" => lab_cmd(args),
        "viz" => viz_cmd(args),
        "memory" | "mem" => memory_cmd(args),
        "verify" => verify_cmd(),
        "help" | "--help" | "-h" => {
            print_help();
            Ok(())
        }
        other => Err(format!("unknown command '{other}' (try `pu help`)").into()),
    }
}

fn print_help() {
    println!(
        "\
pu - parallel-universe research program coordinator

USAGE
  pu <command> [options]

COMMANDS
  catalog [--family NAME] [--limit N]     list hypotheses (default: all 1000)
  show <id>                               full record for one hypothesis
  rank [options]                          triage and print the top results
  simulate [options]                      same, writing out/results.bin
  report <results.bin> [--top K]          stream a result file back
  site [--out DIR]                        generate the static research site
  lab [options]                           pre-registered screened-transfer test
  lab --experiment yukawa                 real-data Yukawa null test (Lee 2020)
  lab --experiment csl                    CSL force-noise cross-check (published sphere anchors)
  viz [--out DIR] [--limit N]              generate the 3D hypothesis atlas
  memory [options]                        print the byte budget of a run
  verify                                  check catalog invariants
  help

RUN OPTIONS (rank / simulate / memory)
  --agents N        logical research tasks admitted (default {DEFAULT_AGENTS})
  --all             investigate all 1000 catalog hypotheses
  --family NAME     restrict to one family (substring match)
  --workers W       OS worker threads (default: min(cores, 4))
  --slots S         max tasks in flight (default {DEFAULT_SLOTS})
  --top K           keep K ranked results (default {DEFAULT_TOP_K})
  --stack-kib X     per-worker stack in KiB (default {DEFAULT_STACK_KIB})
  --out FILE        result sink (simulate defaults to out/results.bin)

WHAT THE NUMBERS MEAN
  A 'subagent' here is a logical research task, not an LLM call: the coordinator
  bounds how many are in flight and how much memory they can touch. The prior,
  testability, information-gain and cost weights are heuristics for ordering
  work; they are not measurements and are not evidence for any universe.

EXAMPLES
  pu verify
  pu catalog --family braneworld --limit 10
  pu show 42
  pu rank --agents 100 --workers 4 --top 10
  pu simulate --all --out out/full.bin
  pu report out/full.bin --top 10
  pu site --out site
  pu lab --seed 7 --noise 0.02 --perms 500
  pu lab --data my_gravity_ratios.csv --grid default
  pu lab --experiment yukawa
  pu viz --out viz
  pu memory --agents 1000"
    );
}

fn value<'a>(args: &'a [String], i: &mut usize, flag: &str) -> Result<&'a str, String> {
    *i += 1;
    args.get(*i)
        .map(String::as_str)
        .ok_or_else(|| format!("{flag} needs a value"))
}

fn parse_usize(raw: &str, flag: &str) -> Result<usize, String> {
    raw.parse()
        .map_err(|_| format!("{flag}: expected a non-negative integer, got '{raw}'"))
}

fn parse_f64(raw: &str, flag: &str) -> Result<f64, String> {
    raw.parse()
        .map_err(|_| format!("{flag}: expected a number, got '{raw}'"))
}

fn parse_id(raw: &str) -> Result<TheoryId, String> {
    raw.trim_start_matches('#')
        .parse()
        .map_err(|_| format!("expected a theory id in 0..{THEORY_COUNT}, got '{raw}'"))
}

fn family_index(raw: &str) -> Result<usize, String> {
    let needle = raw.to_ascii_lowercase();
    FAMILIES
        .iter()
        .position(|f| f.name.to_ascii_lowercase().contains(&needle))
        .ok_or_else(|| format!("unknown family '{raw}' (try `pu catalog` for names)"))
}

fn fmt_bytes(bytes: usize) -> String {
    if bytes >= 1024 * 1024 {
        format!("{:.2} MiB", bytes as f64 / (1024.0 * 1024.0))
    } else if bytes >= 1024 {
        format!("{:.1} KiB", bytes as f64 / 1024.0)
    } else {
        format!("{bytes} B")
    }
}

fn catalog_cmd(args: &[String]) -> CliResult<()> {
    let mut family = None;
    let mut limit = usize::MAX;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--family" | "-f" => family = Some(family_index(value(args, &mut i, "--family")?)?),
            "--limit" | "-n" => limit = parse_usize(value(args, &mut i, "--limit")?, "--limit")?,
            other => return Err(format!("catalog: unknown flag '{other}'").into()),
        }
        i += 1;
    }

    let mut shown = 0usize;
    for t in all_theories() {
        if family.is_some_and(|f| t.family as usize != f) {
            continue;
        }
        if shown >= limit {
            break;
        }
        println!("{t}");
        shown += 1;
    }
    match family {
        Some(f) => println!(
            "-- {shown} shown; family '{}' has 40 hypotheses",
            FAMILIES[f].name
        ),
        None => println!(
            "-- {shown} shown of {THEORY_COUNT} hypotheses in {} families",
            FAMILIES.len()
        ),
    }
    Ok(())
}

fn show_cmd(args: &[String]) -> CliResult<()> {
    let raw = args.first().ok_or("usage: pu show <id>")?;
    let id = parse_id(raw)?;
    let t = theory(id).ok_or_else(|| format!("theory id {id} outside 0..{THEORY_COUNT}"))?;
    let fam = t.family_spec();
    let s = score(&t);
    let tri = triage(s);

    println!("#{:04}", t.id);
    println!("family:      {} ({})", fam.name, fam.domain);
    println!("variant:     {} ({} of 8)", t.variant_name(), t.variant + 1);
    println!("probe:       {} ({} of 5)", t.channel(), t.probe + 1);
    println!("prediction:  {}", t.prediction());
    println!("prior:       {:.2} (family, decayed for variant)", t.prior);
    println!(
        "testability: {:.2}   info gain: {:.2}   cost tier: {}",
        t.testability, t.info_gain, t.cost_tier
    );
    println!("score:       {s:.3}  [{} {}]", tri.short(), tri.label());
    println!(
        "falsifier:   a null {} result at the predicted sensitivity would",
        t.channel()
    );
    println!("             exclude this variant unless another channel confirms it.");
    Ok(())
}

/// The `n` highest-scoring hypotheses, optionally within one family, as ids.
/// Ranking all 1000 costs one TopK heap of `n * 8` bytes plus the id vector.
fn select_ids(n: usize, family: Option<usize>) -> Vec<TheoryId> {
    let cap = if family.is_some() {
        THEORIES_PER_FAMILY
    } else {
        THEORY_COUNT
    };
    // Whole catalog: skip the ranking pass entirely.
    if family.is_none() && n >= cap {
        return (0..THEORY_COUNT as TheoryId).collect();
    }
    let mut top = TopK::new(n.min(cap));
    for t in all_theories() {
        if family.is_none_or(|f| t.family as usize == f) {
            top.push(t.id, score(&t));
        }
    }
    top.into_sorted()
        .into_iter()
        .map(|ranked| ranked.id)
        .collect()
}

fn rank_cmd(args: &[String], default_sink: bool) -> CliResult<()> {
    let mut all = false;
    let mut saw_agents = false;
    let mut agents = DEFAULT_AGENTS;
    let mut family = None;
    let mut workers = default_workers();
    let mut slots = DEFAULT_SLOTS;
    let mut top_k = DEFAULT_TOP_K;
    let mut stack_kib = DEFAULT_STACK_KIB;
    let mut sink_path = if default_sink {
        Some(PathBuf::from("out/results.bin"))
    } else {
        None
    };

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--all" => all = true,
            "--agents" | "-n" => {
                saw_agents = true;
                agents = parse_usize(value(args, &mut i, "--agents")?, "--agents")?;
            }
            "--family" | "-f" => family = Some(family_index(value(args, &mut i, "--family")?)?),
            "--workers" | "-w" => {
                workers = parse_usize(value(args, &mut i, "--workers")?, "--workers")?
            }
            "--slots" | "-s" => slots = parse_usize(value(args, &mut i, "--slots")?, "--slots")?,
            "--top" | "-k" => top_k = parse_usize(value(args, &mut i, "--top")?, "--top")?,
            "--stack-kib" => {
                stack_kib = parse_usize(value(args, &mut i, "--stack-kib")?, "--stack-kib")?
            }
            "--out" | "-o" => sink_path = Some(PathBuf::from(value(args, &mut i, "--out")?)),
            other => return Err(format!("run: unknown flag '{other}'").into()),
        }
        i += 1;
    }
    if all && saw_agents {
        return Err("use either --all or --agents, not both".into());
    }

    let ids = select_ids(if all { THEORY_COUNT } else { agents }, family);
    if ids.is_empty() {
        return Err("task selection is empty".into());
    }

    let mut cfg = RunConfig::new(ids);
    cfg.workers = workers;
    cfg.slots = slots.min(cfg.task_ids.len().max(1));
    cfg.top_k = top_k.min(cfg.task_ids.len());
    cfg.stack_kib = stack_kib;
    cfg.sink_path = sink_path;
    cfg.validate()?;

    if let Some(path) = cfg.sink_path.as_deref() {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
    }

    let report = run(&cfg)?;
    println!(
        "tasks={} completed={} peak_in_flight={} workers={} slots={} top_k={} wall={:?}",
        report.tasks,
        report.completed,
        report.peak_in_flight,
        cfg.workers,
        cfg.slots,
        cfg.top_k,
        report.wall
    );
    match cfg.sink_path.as_deref() {
        Some(path) => println!(
            "checksum=0x{:016x} bytes_written={} path={}",
            report.checksum,
            report.bytes_written,
            path.display()
        ),
        None => println!("checksum=0x{:016x}", report.checksum),
    }
    print_top(&report.top);
    Ok(())
}

fn print_top(top: &[Ranked]) {
    if top.is_empty() {
        println!("(no ranked results)");
        return;
    }
    println!(
        "{:>4}  {:<6}  {:>5}  {:<7}  hypothesis",
        "rank", "id", "score", "triage"
    );
    for (i, ranked) in top.iter().enumerate() {
        let t = theory(ranked.id).expect("catalog id");
        let tri = triage(ranked.score());
        println!(
            "{:>4}  #{:<5}  {:>5.3}  {:<7}  {}",
            i + 1,
            ranked.id,
            ranked.score(),
            tri.short(),
            t
        );
    }
}

fn report_cmd(args: &[String]) -> CliResult<()> {
    let mut path: Option<PathBuf> = None;
    let mut top_k = DEFAULT_TOP_K;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--top" | "-k" => top_k = parse_usize(value(args, &mut i, "--top")?, "--top")?,
            other if !other.starts_with('-') && path.is_none() => path = Some(PathBuf::from(other)),
            other => return Err(format!("report: unexpected '{other}'").into()),
        }
        i += 1;
    }
    let path = path.ok_or("usage: pu report <results.bin> [--top K]")?;
    // No file can contain more than THEORY_COUNT distinct catalog ids.
    let top_k = top_k.min(THEORY_COUNT);

    let mut top = TopK::new(top_k);
    let mut seen = [false; THEORY_COUNT];
    let mut duplicates = 0u64;
    let mut out_of_range = 0u64;
    let stats = read_results(&path, |r| {
        if (r.id as usize) < THEORY_COUNT {
            if seen[r.id as usize] {
                duplicates += 1;
            }
            seen[r.id as usize] = true;
        } else {
            out_of_range += 1;
        }
        top.push(r.id, r.score);
    })?;
    println!(
        "file={} records={} bytes={} checksum=0x{:016x}",
        path.display(),
        stats.records,
        stats.bytes,
        stats.checksum
    );
    println!("duplicates={duplicates} out_of_range={out_of_range}");
    print_top(&top.into_sorted());
    Ok(())
}

fn site_cmd(args: &[String]) -> CliResult<()> {
    let mut out = PathBuf::from("site");
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--out" | "-o" => out = PathBuf::from(value(args, &mut i, "--out")?),
            other => return Err(format!("site: unknown flag '{other}'").into()),
        }
        i += 1;
    }
    let stats = pu_site::generate(&out)?;
    println!(
        "site written to {} ({} pages, {} families, {} hypotheses, {} references)",
        out.display(),
        stats.pages,
        stats.families,
        stats.theories,
        stats.references
    );
    Ok(())
}

fn lab_cmd(args: &[String]) -> CliResult<()> {
    use pu_lab::transfer::{Dataset, Grid};

    let mut cfg = pu_lab::LabConfig::new();
    let mut grid = "default";
    let mut experiment = "transfer";
    let mut data_path: Option<String> = None;
    let mut figure_path: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--experiment" => experiment = value(args, &mut i, "--experiment")?,
            "--seed" => cfg.seed = parse_usize(value(args, &mut i, "--seed")?, "--seed")? as u64,
            "--noise" => cfg.noise = parse_f64(value(args, &mut i, "--noise")?, "--noise")?,
            "--perms" => {
                cfg.permutations = parse_usize(value(args, &mut i, "--perms")?, "--perms")?
            }
            "--injections" => {
                cfg.injections = parse_usize(value(args, &mut i, "--injections")?, "--injections")?
            }
            "--truth-m" => cfg.truth.0 = parse_f64(value(args, &mut i, "--truth-m")?, "--truth-m")?,
            "--truth-z" => cfg.truth.1 = parse_f64(value(args, &mut i, "--truth-z")?, "--truth-z")?,
            "--grid" => grid = value(args, &mut i, "--grid")?,
            "--figure" => figure_path = Some(value(args, &mut i, "--figure")?.to_string()),
            "--data" => data_path = Some(value(args, &mut i, "--data")?.to_string()),
            other => return Err(format!("lab: unknown flag '{other}'").into()),
        }
        i += 1;
    }
    if experiment == "csl" {
        println!("{}", pu_lab::csl::AnchorReport::run());
        return Ok(());
    }
    if experiment == "yukawa" {
        let ds = match data_path.as_deref() {
            Some(path) => pu_lab::yukawa::Dataset::parse_csv(&std::fs::read_to_string(path)?)
                .map_err(|e| format!("{path}: {e}"))?,
            None => pu_lab::yukawa::Dataset::bundled(),
        };
        println!("{}", pu_lab::yukawa::analyze(&ds));
        return Ok(());
    }
    if experiment != "transfer" {
        return Err(format!("lab: unknown experiment '{experiment}' (transfer|yukawa|csl)").into());
    }
    if let Some(path) = data_path.as_deref() {
        let text = std::fs::read_to_string(path)?;
        cfg.data = Some(Dataset::parse_csv(&text).map_err(|e| format!("{path}: {e}"))?);
        cfg.data_label = path.to_string();
    }

    cfg.grid = match grid {
        "coarse" => Grid::coarse(),
        "default" | "fine" => Grid::default_grid(),
        other => return Err(format!("lab: unknown grid '{other}' (coarse|default)").into()),
    };
    if !(cfg.noise.is_finite() && cfg.noise > 0.0 && cfg.noise < 1.0) {
        return Err("lab: --noise must be in (0, 1)".into());
    }
    if cfg.permutations == 0 || cfg.injections == 0 {
        return Err("lab: --perms and --injections must be > 0".into());
    }
    if !(cfg.truth.0 >= 0.0 && cfg.truth.1 > 0.0) {
        return Err("lab: --truth-m >= 0 and --truth-z > 0 are required".into());
    }

    let report = pu_lab::run(&cfg);
    print!("{report}");
    if let Some(path) = figure_path.as_deref() {
        let figure = if path.ends_with(".tex") {
            pu_lab::transfer::contour_tikz(&report.data, &cfg.grid, &report.fit, 720, 540)
        } else {
            pu_lab::transfer::contour_svg(&report.data, &cfg.grid, &report.fit, 720, 540)
        };
        std::fs::write(path, figure)?;
        println!("\nfigure written to {path}");
    }
    Ok(())
}

fn viz_cmd(args: &[String]) -> CliResult<()> {
    let mut out = PathBuf::from("viz");
    let mut limit = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--out" | "-o" => out = PathBuf::from(value(args, &mut i, "--out")?),
            "--limit" => limit = Some(parse_usize(value(args, &mut i, "--limit")?, "--limit")?),
            other => return Err(format!("viz: unknown flag '{other}'").into()),
        }
        i += 1;
    }
    let stats = pu_viz::generate_n(&out, limit)?;
    println!(
        "atlas written to {} ({} illustrated, {} kept, {} retired)",
        out.display(),
        stats.generated,
        stats.kept,
        stats.retired
    );
    Ok(())
}

fn memory_cmd(args: &[String]) -> CliResult<()> {
    let mut agents = DEFAULT_AGENTS;
    let mut workers = default_workers();
    let mut slots = DEFAULT_SLOTS;
    let mut top_k = DEFAULT_TOP_K;
    let mut stack_kib = DEFAULT_STACK_KIB;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--agents" | "-n" => {
                agents = parse_usize(value(args, &mut i, "--agents")?, "--agents")?
            }
            "--workers" | "-w" => {
                workers = parse_usize(value(args, &mut i, "--workers")?, "--workers")?
            }
            "--slots" | "-s" => slots = parse_usize(value(args, &mut i, "--slots")?, "--slots")?,
            "--top" | "-k" => top_k = parse_usize(value(args, &mut i, "--top")?, "--top")?,
            "--stack-kib" => {
                stack_kib = parse_usize(value(args, &mut i, "--stack-kib")?, "--stack-kib")?
            }
            other => return Err(format!("memory: unknown flag '{other}'").into()),
        }
        i += 1;
    }
    let tasks = agents.min(THEORY_COUNT);
    let b = budget(tasks, workers, slots, top_k, stack_kib, SINK_BUFFER);

    println!(
        "heap-resident budget for tasks={tasks} workers={workers} slots={slots} top_k={top_k}"
    );
    println!(
        "  work queue        {:>5} slots x {:>2} B = {:>7}",
        slots, b.task_record, b.work_queue
    );
    println!(
        "  result queue      {:>5} slots x {:>2} B = {:>7}",
        slots, b.result_record, b.result_queue
    );
    println!(
        "  top-K heap        {:>5} x {:>2} B       = {:>7}",
        top_k, b.ranked_record, b.topk
    );
    println!(
        "  result buffer     {:>5} x {:>2} B       = {:>7}",
        tasks, b.result_record, b.result_buffer
    );
    println!(
        "  sink buffer       {:>24} = {:>7}",
        format!("{} B", SINK_BUFFER),
        b.sink_buffer
    );
    println!("  {}", "-".repeat(48));
    println!(
        "  heap total        {:>24} = {}",
        b.heap_total,
        fmt_bytes(b.heap_total)
    );
    println!(
        "  worker stacks     {:>5} x {:>4} KiB       = {} (virtual)",
        workers,
        stack_kib,
        fmt_bytes(b.worker_stacks)
    );
    println!(
        "  resident total    {:>24} = {}",
        b.resident_total,
        fmt_bytes(b.resident_total)
    );
    println!(
        "  reference: the full catalog materialized would be {} ({});",
        b.catalog_materialized,
        fmt_bytes(b.catalog_materialized)
    );
    println!("  a run streams it instead and never allocates that.");
    Ok(())
}

fn verify_cmd() -> CliResult<()> {
    let stats = pu_core::catalog::audit();
    println!("catalog hypotheses     {}", stats.theories);
    println!("unique ids             {}", stats.unique_ids);
    println!("unique descriptions    {}", stats.unique_descriptions);
    println!("per family             {:?}", stats.per_family);
    println!("per variant            {:?}", stats.per_variant);
    println!("per probe              {:?}", stats.per_probe);
    println!(
        "record sizes           Theory {} B, TheoryResult {} B, Ranked {} B, task {} B",
        size_of::<Theory>(),
        size_of::<TheoryResult>(),
        size_of::<Ranked>(),
        size_of::<u16>()
    );
    let pass = stats.theories == 1000
        && stats.unique_ids == 1000
        && stats.unique_descriptions == 1000
        && stats.per_family == [40; FAMILY_COUNT]
        && stats.per_variant == [125; 8]
        && stats.per_probe == [200; 5];
    if pass {
        println!("PASS");
        Ok(())
    } else {
        Err("catalog invariants failed".into())
    }
}
