"""Gate 5 strict suite: blind B-only reconstruction with pre-registered tests.

The heavy fixture generates the 48 pre-registered cases, runs the standalone
reconstructor in a sandbox that contains no truth file, freezes the prediction
digest, and then unblinds with `gate5_analyze.py`.  Every criterion in
`GATE5_PREREGISTRATION.md` is asserted here; a failure is a Gate-5 failure,
not a reason to relax a threshold.
"""
from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "out", "gate5")
RECON = os.path.join(ROOT, "gate5_reconstruct.py")
ANALYZE = os.path.join(ROOT, "gate5_analyze.py")
BLIND_KEYS = {"id", "d", "d0", "v0", "dt", "mu"}


def _cases(report, gamma):
    return [r for r in report["cases"]
            if abs(float(r["gamma"]) - gamma) < 1e-9]


def _r2(y, yhat):
    y = np.asarray(y, float)
    yhat = np.asarray(yhat, float)
    return 1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2)


@pytest.fixture(scope="module")
def gate5(tmp_path_factory):
    """Run the pre-registered blind protocol on the generated cases.

    The 48-case generation is the production step (`python gate5.py`).  If the
    files are absent the fixture regenerates them, so the suite is self
    contained; the saved data is spot-checked against fresh cases by
    `test_generator_reproduces_saved_cases`.
    """
    import gate5 as gen

    os.makedirs(OUT, exist_ok=True)
    blind_path = os.path.join(OUT, "blind.npz")
    truth_path = os.path.join(OUT, "truth.npz")
    if not (os.path.exists(blind_path) and os.path.exists(truth_path)):
        gen.run_all(OUT, verbose=False)

    with open(os.path.join(OUT, "generation.json")) as f:
        meta = json.load(f)
    assert meta["n_cases"] == 48
    assert meta["blind_keys"] == ["id", "d", "d0", "v0", "dt", "mu"]
    assert "id_permutation_seed" in meta
    with np.load(blind_path, allow_pickle=False) as z:
        blind = {k: z[k] for k in z.files}
    with np.load(truth_path, allow_pickle=False) as z:
        truth = {k: z[k] for k in z.files}

    # The reconstructor sees only this sandbox: its own source and blind.npz.
    sandbox = tmp_path_factory.mktemp("gate5_blind")
    shutil.copy(RECON, os.path.join(sandbox, "gate5_reconstruct.py"))
    shutil.copy(blind_path, os.path.join(sandbox, "blind.npz"))
    proc = subprocess.run(
        [sys.executable, "gate5_reconstruct.py",
         "--blind", "blind.npz",
         "--out", "predictions.csv",
         "--sha", "predictions.sha256"],
        cwd=sandbox, capture_output=True, text=True)
    assert proc.returncode == 0, (
        f"reconstructor failed\nstdout:\n{proc.stdout}\n"
        f"stderr:\n{proc.stderr}")

    pred_path = os.path.join(OUT, "predictions.csv")
    sha_path = os.path.join(OUT, "predictions.sha256")
    shutil.copy(os.path.join(sandbox, "predictions.csv"), pred_path)
    shutil.copy(os.path.join(sandbox, "predictions.sha256"), sha_path)

    proc2 = subprocess.run(
        [sys.executable, ANALYZE,
         "--pred", pred_path,
         "--sha", sha_path,
         "--truth", truth_path,
         "--report", os.path.join(OUT, "report.md"),
         "--json", os.path.join(OUT, "report.json")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc2.returncode == 0, (
        f"analyzer failed\nstdout:\n{proc2.stdout}\n"
        f"stderr:\n{proc2.stderr}")

    with open(os.path.join(OUT, "report.json")) as f:
        report = json.load(f)

    return {
        "blind": blind,
        "truth": truth,
        "report": report,
        "sandbox": str(sandbox),
        "blind_path": blind_path,
        "truth_path": truth_path,
        "pred_path": pred_path,
        "sha_path": sha_path,
    }


# ---------------------------------------------------------------------------
# G5.1: blindness is structural, not a promise
# ---------------------------------------------------------------------------


def test_blind_file_schema(gate5):
    """Blind file has exactly the six allowed keys and no label."""
    blind = gate5["blind"]
    assert set(blind) == BLIND_KEYS
    ids = [str(x) for x in np.atleast_1d(blind["id"])]
    assert len(ids) == 48
    assert len(set(ids)) == 48
    assert set(ids) == {f"c{k:03d}" for k in range(48)}

    assert blind["d"].shape == (48, 1848, 3)
    assert blind["d0"].shape == (48, 3)
    assert blind["v0"].shape == (48, 3)
    assert np.isscalar(blind["dt"]) or blind["dt"].shape == ()
    assert np.isscalar(blind["mu"]) or blind["mu"].shape == ()

    assert np.all(np.isfinite(blind["d"]))
    assert np.all(np.isfinite(blind["d0"]))
    assert np.all(np.isfinite(blind["v0"]))
    assert np.max(np.abs(blind["d"][:, :, 2])) < 1e-14
    assert np.max(np.abs(blind["d"][:, 0, :] - blind["d0"])) < 1e-12

    for forbidden in ("gamma", "A_true", "T_true", "s", "theta", "seed"):
        assert forbidden not in blind


def test_generator_reproduces_saved_cases(gate5):
    """Three saved cases match a fresh run of the same pre-registered seeds."""
    from pairbulk import PairBulk
    import gate5 as gen

    pb = PairBulk()
    blind = gate5["blind"]
    truth = gate5["truth"]
    for seed, gamma in ((5000, 0.0), (6100, 0.10), (6200, 0.25)):
        case = gen.make_case(pb, seed, gamma)
        diff = np.max(np.abs(blind["d0"] - case["d0"]), axis=1)
        j = int(np.argmin(diff))
        assert diff[j] < 1e-12, f"seed {seed} not found in blind file"
        assert abs(float(truth["gamma"][j]) - gamma) < 1e-12
        assert abs(float(truth["A_true"][j]) - case["A_true"]) < 1e-12
        assert np.max(np.abs(truth["T_true"][j] - case["T_true"])) < 1e-12
        assert np.max(np.abs(blind["d"][j] - case["d"])) < 1e-12


def test_reconstructor_is_blind():
    """AST scan: the reconstructor cannot name source-universe quantities."""
    src = open(RECON, encoding="utf-8").read()
    tree = ast.parse(src)
    forbidden = {
        "gamma", "xA", "vA", "m_A", "PairBulk",
        "build_universe_a", "build_universe_b",
        "truth", "seed", "gate5", "nbody", "pairbulk", "config",
    }
    allowed_imports = {"argparse", "csv", "hashlib", "os", "numpy",
                       "__future__"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            assert node.id not in forbidden, f"forbidden name {node.id}"
        elif isinstance(node, ast.Attribute):
            assert node.attr not in forbidden, f"forbidden attr {node.attr}"
        elif isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] in allowed_imports, (
                    f"forbidden import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            assert root in allowed_imports, f"forbidden import {node.module}"
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            assert "truth" not in low
            assert "gamma" not in low


def test_reconstructor_rejects_extra_keys(gate5, tmp_path):
    """A blind file carrying a label is rejected, not silently ignored."""
    with np.load(gate5["blind_path"], allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
    data["gamma"] = np.zeros(48)
    bad = os.path.join(tmp_path, "bad.npz")
    np.savez(bad, **data)
    proc = subprocess.run(
        [sys.executable, RECON, "--blind", bad,
         "--out", os.path.join(tmp_path, "p.csv"),
         "--sha", os.path.join(tmp_path, "p.sha")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "blind file keys" in (proc.stdout + proc.stderr)


# ---------------------------------------------------------------------------
# Estimator unit tests, independent of the blind data
# ---------------------------------------------------------------------------


def test_estimator_recovers_synthetic_tensor():
    """A static injected tensor is recovered to numerical precision."""
    import gate5_reconstruct as gr

    mu = 0.25 * 1.0002
    a = 0.06
    d0 = np.array([a, 0.0, 0.0])
    v0 = np.array([0.0, math.sqrt(mu / a), 0.0])
    dt = 1e-4
    n = 1848
    dk = gr.integrate_isolated(d0, v0, dt, n, mu)

    tensor = np.array([[0.7, 0.2], [0.2, -0.3]])
    delta = gr.integrate_basis(dk, dt, tensor, mu)
    d_obs = np.zeros((n, 3))
    d_obs[:, :2] = dk + delta

    rec = gr.estimate_tensor(d_obs, d0, v0, dt, mu)
    assert np.max(np.abs(rec["T_rec"] - tensor)) < 1e-10
    assert abs(rec["A_rec"] - np.linalg.norm(tensor)) < 1e-10
    assert rec["cond"] < 100.0


def test_estimator_zero_signal():
    """No tide gives a zero amplitude, not a noise floor."""
    import gate5_reconstruct as gr

    mu = 0.25 * 1.0002
    a = 0.06
    d0 = np.array([a, 0.0, 0.0])
    v0 = np.array([0.0, math.sqrt(mu / a), 0.0])
    dt = 1e-4
    n = 1848
    dk = gr.integrate_isolated(d0, v0, dt, n, mu)
    d_obs = np.zeros((n, 3))
    d_obs[:, :2] = dk
    rec = gr.estimate_tensor(d_obs, d0, v0, dt, mu)
    assert rec["A_rec"] < 1e-12


# ---------------------------------------------------------------------------
# Frozen predictions and unblinding order
# ---------------------------------------------------------------------------


def test_predictions_digest_frozen(gate5):
    """Predictions were hashed before truth was opened; sandbox had no truth."""
    sha = open(gate5["sha_path"]).read().strip()
    assert len(sha) == 64
    actual = hashlib.sha256(open(gate5["pred_path"], "rb").read()).hexdigest()
    assert actual == sha
    assert gate5["report"]["predictions_sha256"] == sha

    sandbox = gate5["sandbox"]
    names = set(os.listdir(sandbox))
    assert "truth.npz" not in names
    assert {"gate5_reconstruct.py", "blind.npz",
            "predictions.csv", "predictions.sha256"} <= names


def test_analyzer_refuses_tampered_predictions(gate5, tmp_path):
    """A modified prediction with the old digest must not be unblinded."""
    rows = list(csv.DictReader(open(gate5["pred_path"], newline="")))
    rows[0]["A_rec"] = str(float(rows[0]["A_rec"]) + 1.0)
    tampered = os.path.join(tmp_path, "predictions.csv")
    with open(tampered, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    shutil.copy(gate5["sha_path"], os.path.join(tmp_path, "predictions.sha256"))

    report = os.path.join(tmp_path, "report.md")
    proc = subprocess.run(
        [sys.executable, ANALYZE,
         "--pred", tampered,
         "--sha", os.path.join(tmp_path, "predictions.sha256"),
         "--truth", gate5["truth_path"],
         "--report", report,
         "--json", os.path.join(tmp_path, "report.json")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "digest mismatch" in (proc.stdout + proc.stderr).lower()
    assert not os.path.exists(report)


# ---------------------------------------------------------------------------
# Pre-registered criteria G5.2-G5.10
# ---------------------------------------------------------------------------


def test_g5_2_null_sensitivity(gate5):
    report = gate5["report"]
    null = _cases(report, 0.0)
    assert len(null) == 16
    a_thr = float(np.percentile([r["A_rec"] for r in null], 95.0))
    assert abs(a_thr - report["a_thr"]) < 1e-12
    assert a_thr < 0.02, f"A_thr={a_thr:.6e}"


def test_g5_3_null_false_positives(gate5):
    report = gate5["report"]
    null = _cases(report, 0.0)
    a_thr = report["a_thr"]
    n_exceed = sum(1 for r in null if r["A_rec"] > a_thr)
    assert n_exceed <= 1, f"{n_exceed}/16 null cases exceed A_thr"
    assert max(r["A_rec"] for r in null) < 0.05


def test_g5_4_detection_strong(gate5):
    report = gate5["report"]
    strong = _cases(report, 0.25)
    n = sum(1 for r in strong if r["A_rec"] > report["a_thr"])
    assert len(strong) == 8
    assert n >= 7, f"detected {n}/8 at gamma=0.25"


def test_g5_5_detection_mid(gate5):
    report = gate5["report"]
    mid = _cases(report, 0.10)
    n = sum(1 for r in mid if r["A_rec"] > report["a_thr"])
    assert len(mid) == 8
    assert n >= 6, f"detected {n}/8 at gamma=0.10"


def test_g5_6_recovery_bias_strong(gate5):
    strong = _cases(gate5["report"], 0.25)
    ratios = np.array([r["ratio"] for r in strong], float)
    med = float(np.median(ratios))
    assert 0.85 <= med <= 1.15, f"median ratio {med:.6f}"


def test_g5_7_recovery_bias_mid(gate5):
    mid = _cases(gate5["report"], 0.10)
    ratios = np.array([r["ratio"] for r in mid], float)
    med = float(np.median(ratios))
    assert 0.80 <= med <= 1.20, f"median ratio {med:.6f}"


def test_g5_8_pooled_linearity(gate5):
    cases = _cases(gate5["report"], 0.10) + _cases(gate5["report"], 0.25)
    assert len(cases) == 16
    x = np.array([r["A_true"] for r in cases], float)
    y = np.array([r["A_rec"] for r in cases], float)
    slope, intercept = np.polyfit(x, y, 1)
    r2 = _r2(y, slope * x + intercept)
    assert r2 > 0.95, f"R2={r2:.6f}"
    assert 0.85 <= slope <= 1.15, f"slope={slope:.6f}"
    assert abs(intercept) < 0.02, f"intercept={intercept:.6e}"

    fit = gate5["report"]["pooled_fit"]
    assert abs(fit["slope"] - slope) < 1e-10
    assert abs(fit["intercept"] - intercept) < 1e-10
    assert abs(fit["r2"] - r2) < 1e-10


def test_g5_9_seed_variance(gate5):
    strong = _cases(gate5["report"], 0.25)
    ratios = np.array([r["ratio"] for r in strong], float)
    cv = float(np.std(ratios, ddof=0) / np.mean(ratios))
    assert cv < 0.20, f"CV={cv:.6f}"


def test_g5_10_no_silent_exclusion(gate5):
    report = gate5["report"]
    blind_ids = [str(x) for x in np.atleast_1d(gate5["blind"]["id"])]
    truth_ids = [str(x) for x in np.atleast_1d(gate5["truth"]["id"])]
    report_ids = [r["id"] for r in report["cases"]]
    assert len(report["cases"]) == 48
    assert report_ids == blind_ids
    assert truth_ids == blind_ids
    assert len(set(report_ids)) == 48
    for r in report["cases"]:
        assert r["n_samples"] == 1848
        assert np.isfinite(r["A_rec"])
        assert np.isfinite(r["A_true"])
        assert np.isfinite(r["cond"])
        assert r["cond"] < 100.0


# ---------------------------------------------------------------------------
# Diagnostic only: tensor-component accuracy (not a pass criterion)
# ---------------------------------------------------------------------------


def test_tensor_component_error_diagnostic(gate5):
    """Component errors are a few percent and exceed the amplitude bias.

    Gate 5's pre-registered target is the amplitude ``A = ||T||_F``.  This
    test does not gate the run; it checks that the separately reported
    component-level diagnostic is consistent with the per-case predictions
    and stays within broad sanity bounds.
    """
    rep = gate5["report"]
    truth = gate5["truth"]
    diag = rep["tensor_component_error"]
    assert set(diag) == {"0.05", "0.10", "0.25", "0.50", "1.00"}

    ids = [str(x) for x in np.atleast_1d(truth["id"])]
    by_id = {r["id"]: r for r in rep["cases"]}

    for g in (0.05, 0.10, 0.25, 0.50, 1.00):
        errs = []
        for k, case_id in enumerate(ids):
            if abs(float(truth["gamma"][k]) - g) > 1e-9:
                continue
            row = by_id[case_id]
            t_rec = np.array([[row["Txx_rec"], row["Txy_rec"]],
                              [row["Txy_rec"], row["Tyy_rec"]]], float)
            t_true = np.asarray(truth["T_true"][k], float)
            errs.append(float(np.linalg.norm(t_rec - t_true)
                              / np.linalg.norm(t_true)))
        e = diag[f"{g:.2f}"]
        assert e["n"] == len(errs)
        assert e["n"] == (8 if g in (0.05, 0.10, 0.25) else 4)
        assert abs(np.median(errs) - e["median_rel_frobenius"]) < 1e-12
        assert abs(np.max(errs) - e["max_rel_frobenius"]) < 1e-12

        # Broad sanity bounds, not tuned: the component error is a few
        # percent and never dominates the signal.
        assert 0.01 < e["median_rel_frobenius"] < 0.10
        assert e["max_rel_frobenius"] < 0.20

        # The amplitude (pre-registered target) must be recovered better
        # than the individual components (diagnostic).
        rs = [r for r in rep["cases"] if abs(r["gamma"] - g) < 1e-9]
        amp_bias = abs(1.0 - float(np.median([r["ratio"] for r in rs])))
        assert e["median_rel_frobenius"] > amp_bias
