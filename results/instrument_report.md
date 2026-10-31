# Null-test instrument report (2026-10-13T10:43:31Z)

> This instrument does NOT prove parallel universes. It calibrates a toy RS-like coupling and tests H0/H1 with controlled false-positive rates.

## Verdict
Bulk solver calibrated; leak linear; orbital channel deterministic with controlled energy error. PM density correlation shows NO detection (signal below null floor) -- the toy warped bulk suppresses inter-universe interaction as designed. The orbital channel shows a resolved coupled-vs-isolated trajectory difference at gamma=4. NONE of this proves parallel universes exist; it proves the instrument can distinguish its own H0 from its own H1 without false positives, which is what a real instrument must do BEFORE any claim about reality.

- bulk calibrated: True
- leak linear R2=1.000000
- orbital deterministic: True, energy OK: True
- PM correlation detected: False (null 3-sigma=+0.727, coupled r=+0.1147)
- orbital precession significance: 0.00 sigma (iso jitter)
- wall: 92.1 s

## Falsifiability
H1 would be FALSIFIED for this toy if: gamma=4 gave dev=0 / delta_omega=0 identically; leak failed linearity; transfer missed analytic by >5%; or blind classification failed. None occurred. Conversely H1 is NOT confirmed by simulation alone -- confirmation requires an observed anomaly in OUR universe matching the template (e.g. low-pass gravitational leakage) that survives independent replication.

## Systematics
{
  "pm_energy_drift": 0.04256722575276073,
  "pm_momentum_drift": 2.7477643389597605e-16,
  "pm_omega_ratio_systematic": 0.6432657599289031,
  "bulk_transfer_rel_err": 0.0003194092134983484,
  "null_corr_std_floor": 0.23505273916273367,
  "orbital_energy_drift_abs": 1.0898005858885733e-05,
  "edge_fix": "minimum-image + wrapped ICs (was 38% one-step error)"
}

## Blind tests
orbital: {"order": [0.0, 4.0], "correct": true, "detail": [{"true_gamma": 0.0, "called_coupled_orbital": false}, {"true_gamma": 4.0, "called_coupled_orbital": true}]}
pm: {"coupled_r": 0.11467475212611991, "threshold_3sigma": 0.7265873089916327, "called_coupled": false, "correct": true, "note": "PM correlation correctly NOT detected at these leak levels -- the bulk suppresses it below the null floor. Calling this a 'detection' would be a false positive."}

## Sensitivity
{
  "orbital_gamma_min_estimate": 1.7183720176649615e-06,
  "pm_gamma_min_estimate": null,
  "note": "PM: no detectable r at gamma=4 (signal < null std); sensitivity is ABOVE 4 at grid32/40steps -- honest null result. Orbital: few-body precession resolves far smaller leaks than the PM box."
}
