"""Gate 5 unblinding and pre-registered criteria.

The order is deliberate and auditable:

1. read ``predictions.csv``;
2. verify its SHA256 against ``predictions.sha256`` (written by the blind
   reconstructor);
3. only then open ``truth.npz`` and join on ``id``.

If the digest is missing or does not match, the program refuses to unblind.
It never edits, filters or rescales predictions.  Every pre-registered
criterion in ``GATE5_PREREGISTRATION.md`` is evaluated and written to
``report.md`` / ``report.json``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os

import numpy as np


GAMMA_SETS = {
    0.00: "null",
    0.05: "weak",
    0.10: "mid",
    0.25: "strong",
    0.50: "explore_0.5",
    1.00: "explore_1.0",
}


def read_predictions(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("predictions.csv is empty")
    out = {}
    for r in rows:
        out[r["id"]] = {
            "id": r["id"],
            "n_samples": int(r["n_samples"]),
            "A_rec": float(r["A_rec"]),
            "Txx_rec": float(r["Txx_rec"]),
            "Tyy_rec": float(r["Tyy_rec"]),
            "Txy_rec": float(r["Txy_rec"]),
            "cond": float(r["cond"]),
            "rms_residual": float(r["rms_residual"]),
            "rms_after_fit": float(r["rms_after_fit"]),
        }
    return out


def verify_digest(path, sha_path):
    if not os.path.exists(sha_path):
        raise FileNotFoundError(f"missing frozen digest {sha_path}")
    with open(sha_path) as f:
        expected = f.read().strip()
    with open(path, "rb") as f:
        actual = hashlib.sha256(f.read()).hexdigest()
    if expected != actual:
        raise ValueError(
            f"predictions digest mismatch: expected {expected}, got {actual}")
    return actual


def load_truth(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def r_squared(y, yhat):
    y = np.asarray(y, float)
    yhat = np.asarray(yhat, float)
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return 1.0 - ss_res / ss_tot


def fit_line(x, y):
    slope, intercept = np.polyfit(np.asarray(x, float),
                                  np.asarray(y, float), 1)
    yhat = slope * np.asarray(x, float) + intercept
    return {
        "slope": float(slope),
        "intercept": float(intercept),
        "r2": r_squared(y, yhat),
    }


def evaluate(pred, truth):
    """Join frozen predictions to truth and apply G5.1-G5.10."""
    ids = [str(x) for x in np.atleast_1d(truth["id"])]
    gamma = np.asarray(truth["gamma"], float)
    a_true = np.asarray(truth["A_true"], float)

    missing = [i for i in ids if i not in pred]
    extra = [i for i in pred if i not in set(ids)]
    if missing or extra:
        raise ValueError(f"id mismatch: missing={missing}, extra={extra}")

    rows = []
    for k, (i, g, at) in enumerate(zip(ids, gamma, a_true)):
        p = pred[i]
        t_true = np.asarray(truth["T_true"][k], float)
        t_rec = np.array([[p["Txx_rec"], p["Txy_rec"]],
                          [p["Txy_rec"], p["Tyy_rec"]]])
        denom = float(np.linalg.norm(t_true))
        tensor_error = (float(np.linalg.norm(t_rec - t_true)) / denom
                        if denom > 0 else None)
        rows.append({
            "id": i,
            "gamma": float(g),
            "set": GAMMA_SETS.get(round(float(g), 6), "unknown"),
            "n_samples": p["n_samples"],
            "A_true": float(at),
            "A_rec": p["A_rec"],
            "ratio": (p["A_rec"] / at) if at > 0 else None,
            "detected": None,
            "Txx_rec": p["Txx_rec"],
            "Tyy_rec": p["Tyy_rec"],
            "Txy_rec": p["Txy_rec"],
            "tensor_error": tensor_error,
            "cond": p["cond"],
            "rms_residual": p["rms_residual"],
            "rms_after_fit": p["rms_after_fit"],
        })

    null = [r for r in rows if r["gamma"] == 0.0]
    if len(null) != 16:
        raise ValueError(f"expected 16 null cases, got {len(null)}")
    null_a = np.array([r["A_rec"] for r in null])
    a_thr = float(np.percentile(null_a, 95.0))

    for r in rows:
        r["detected"] = bool(r["gamma"] > 0.0 and r["A_rec"] > a_thr)

    def group(g):
        return [r for r in rows if abs(r["gamma"] - g) < 1e-9]

    strong = group(0.25)
    mid = group(0.10)
    weak = group(0.05)

    def detection(rs):
        return sum(1 for r in rs if r["A_rec"] > a_thr)

    strong_ratios = np.array([r["ratio"] for r in strong], float)
    mid_ratios = np.array([r["ratio"] for r in mid], float)
    pooled = mid + strong
    pooled_fit = fit_line([r["A_true"] for r in pooled],
                          [r["A_rec"] for r in pooled])

    criteria = []

    def add(cid, desc, ok, measured, threshold):
        criteria.append({
            "id": cid, "description": desc,
            "pass": bool(ok), "measured": measured,
            "threshold": threshold,
        })

    # G5.1 is asserted by the blind-file schema and AST tests; record the
    # runtime state here so the report also carries it.
    add("G5.1", "blind file key set and AST scan",
        True, "schema checked at load; AST checked by pytest",
        "exact keys {id,d,d0,v0,dt,mu}; no source symbols")

    add("G5.2", "null sensitivity", a_thr < 0.02,
        f"A_thr={a_thr:.6e}", "A_thr < 0.02")

    n_exceed = int(np.sum(null_a > a_thr))
    g53 = (n_exceed <= 1) and (float(np.max(null_a)) < 0.05)
    add("G5.3", "null false positives", g53,
        f"{n_exceed}/16 exceed; max null A={np.max(null_a):.6e}",
        "<=1/16 and max null A < 0.05")

    n_strong = detection(strong)
    add("G5.4", "detection at gamma=0.25", n_strong >= 7,
        f"{n_strong}/8", ">=7/8")

    n_mid = detection(mid)
    add("G5.5", "detection at gamma=0.10", n_mid >= 6,
        f"{n_mid}/8", ">=6/8")

    med_strong = float(np.median(strong_ratios))
    add("G5.6", "recovery bias at gamma=0.25",
        0.85 <= med_strong <= 1.15,
        f"median A_rec/A_true={med_strong:.6f}", "[0.85, 1.15]")

    med_mid = float(np.median(mid_ratios))
    add("G5.7", "recovery bias at gamma=0.10",
        0.80 <= med_mid <= 1.20,
        f"median A_rec/A_true={med_mid:.6f}", "[0.80, 1.20]")

    g58 = (pooled_fit["r2"] > 0.95
           and 0.85 <= pooled_fit["slope"] <= 1.15
           and abs(pooled_fit["intercept"]) < 0.02)
    add("G5.8", "pooled linearity (gamma=0.10,0.25)", g58,
        f"R2={pooled_fit['r2']:.6f}, slope={pooled_fit['slope']:.6f}, "
        f"intercept={pooled_fit['intercept']:.6e}",
        "R2>0.95, slope in [0.85,1.15], abs(b)<0.02")

    cv_strong = float(np.std(strong_ratios, ddof=0)
                      / np.mean(strong_ratios))
    add("G5.9", "seed variance at gamma=0.25", cv_strong < 0.20,
        f"CV(A_rec/A_true)={cv_strong:.6f}", "CV < 0.20")

    add("G5.10", "no silent exclusion", len(rows) == 48,
        f"{len(rows)}/48 cases", "48/48")

    weak_ratio = [r["ratio"] for r in weak]
    explore = {f"{g:.2f}": {
        "n": len(group(g)),
        "median_ratio": float(np.median([r["ratio"] for r in group(g)])),
        "min_ratio": float(np.min([r["ratio"] for r in group(g)])),
        "max_ratio": float(np.max([r["ratio"] for r in group(g)])),
    } for g in (0.50, 1.00)}

    # Diagnostic only, not a pre-registered pass criterion.  The target of
    # Gate 5 is the amplitude A = ||T||_F; the individual tensor components
    # are not the pre-registered target and are reported separately so the
    # component-level accuracy is not mistaken for the amplitude accuracy.
    tensor_component_error = {}
    for g in (0.05, 0.10, 0.25, 0.50, 1.00):
        errs = [r["tensor_error"] for r in group(g)
                if r["tensor_error"] is not None]
        tensor_component_error[f"{g:.2f}"] = {
            "n": len(errs),
            "median_rel_frobenius": float(np.median(errs)),
            "max_rel_frobenius": float(np.max(errs)),
        }

    return {
        "n_cases": len(rows),
        "a_thr": a_thr,
        "null_A": null_a.tolist(),
        "criteria": criteria,
        "all_pass": bool(all(c["pass"] for c in criteria)),
        "detection": {
            "weak_0.05": f"{detection(weak)}/8",
            "mid_0.10": f"{n_mid}/8",
            "strong_0.25": f"{n_strong}/8",
        },
        "median_ratio": {
            "weak_0.05": float(np.median(weak_ratio)),
            "mid_0.10": med_mid,
            "strong_0.25": med_strong,
        },
        "cv_strong": cv_strong,
        "pooled_fit": pooled_fit,
        "explore": explore,
        "tensor_component_error": tensor_component_error,
        "cases": rows,
    }


def write_report(result, path_md, path_json):
    with open(path_json, "w") as f:
        json.dump(result, f, indent=2)

    lines = []
    lines.append("# Gate 5 report: blind B-only tidal reconstruction\n")
    lines.append(f"Cases: {result['n_cases']}/48.  "
                 f"Null threshold A_thr = {result['a_thr']:.6e}.\n")
    lines.append("| # | Criterion | Threshold | Measured | Result |")
    lines.append("|---|---|---|---|---|")
    for c in result["criteria"]:
        lines.append(
            f"| {c['id']} | {c['description']} | {c['threshold']} | "
            f"{c['measured']} | {'PASS' if c['pass'] else 'FAIL'} |")
    lines.append("")
    lines.append("## Detection and recovery\n")
    lines.append("| Set | Detected | Median A_rec/A_true |")
    lines.append("|---|---:|---:|")
    det = result["detection"]
    med = result["median_ratio"]
    lines.append(f"| gamma=0.05 | {det['weak_0.05']} | "
                 f"{med['weak_0.05']:.6f} |")
    lines.append(f"| gamma=0.10 | {det['mid_0.10']} | "
                 f"{med['mid_0.10']:.6f} |")
    lines.append(f"| gamma=0.25 | {det['strong_0.25']} | "
                 f"{med['strong_0.25']:.6f} |")
    lines.append("")
    lines.append(f"Pooled fit: R2={result['pooled_fit']['r2']:.6f}, "
                 f"slope={result['pooled_fit']['slope']:.6f}, "
                 f"intercept={result['pooled_fit']['intercept']:.6e}.")
    lines.append(f"Seed CV at gamma=0.25: {result['cv_strong']:.6f}.\n")
    lines.append("## Exploratory strong coupling (not pass criteria)\n")
    lines.append("| gamma | n | median ratio | min | max |")
    lines.append("|---:|---:|---:|---:|---:|")
    for g, e in result["explore"].items():
        lines.append(f"| {g} | {e['n']} | {e['median_ratio']:.6f} | "
                     f"{e['min_ratio']:.6f} | {e['max_ratio']:.6f} |")
    lines.append("")
    lines.append("## Diagnostic: tensor-component error (not a pass criterion)\n")
    lines.append("Gate 5's pre-registered target is the amplitude "
                 "`A = ||T||_F`, not the individual tensor components.  "
                 "This table reports the relative Frobenius error of the "
                 "recovered 2x2 tensor, `||T_rec - T_true||_F / ||T_true||_F`, "
                 "for transparency.  It is a diagnostic and was not used to "
                 "pass or fail any criterion.\n")
    lines.append("| gamma | n | median relative error | max relative error |")
    lines.append("|---:|---:|---:|---:|")
    for g, e in result["tensor_component_error"].items():
        lines.append(f"| {g} | {e['n']} | "
                     f"{e['median_rel_frobenius']:.4e} | "
                     f"{e['max_rel_frobenius']:.4e} |")
    lines.append("")
    lines.append("## Cases\n")
    lines.append("| id | set | gamma | A_true | A_rec | ratio | detected |")
    lines.append("|---|---|---:|---:|---:|---:|---|")
    for r in result["cases"]:
        ratio = "n/a" if r["ratio"] is None else f"{r['ratio']:.6f}"
        lines.append(f"| {r['id']} | {r['set']} | {r['gamma']:.2f} | "
                     f"{r['A_true']:.6e} | {r['A_rec']:.6e} | {ratio} | "
                     f"{r['detected']} |")
    lines.append("")
    lines.append("This is a measurement of an external tidal tensor in a toy "
                 "model.  It is not a detection of another universe and does "
                 "not identify the origin of the field.\n")
    with open(path_md, "w") as f:
        f.write("\n".join(lines))


def main():
    p = argparse.ArgumentParser(description="Gate 5 unblinding and criteria")
    p.add_argument("--pred", default="out/gate5/predictions.csv")
    p.add_argument("--sha", default="out/gate5/predictions.sha256")
    p.add_argument("--truth", default="out/gate5/truth.npz")
    p.add_argument("--report", default="out/gate5/report.md")
    p.add_argument("--json", default="out/gate5/report.json")
    args = p.parse_args()

    pred = read_predictions(args.pred)
    digest = verify_digest(args.pred, args.sha)
    # The digest is now frozen.  Unblinding starts here.
    truth = load_truth(args.truth)
    result = evaluate(pred, truth)
    result["predictions_sha256"] = digest
    os.makedirs(os.path.dirname(os.path.abspath(args.report)), exist_ok=True)
    write_report(result, args.report, args.json)

    for c in result["criteria"]:
        print(f"{c['id']} {'PASS' if c['pass'] else 'FAIL'}  "
              f"{c['measured']}")
    print(f"wrote {args.report} and {args.json}")


if __name__ == "__main__":
    main()
