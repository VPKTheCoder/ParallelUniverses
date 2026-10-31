"""IceCube 2026 Nobel + BSM reality check (runs in milliseconds).

Nobel citation (2026-10-06, verified 2026-10-13):
  Francis Halzen, "for decisive contributions to the IceCube Neutrino
  Observatory and the discovery of high-energy neutrinos of astrophysical
  origin" (nobelprize.org/prizes/physics/2026/press-release/).

What IceCube's beyond-Standard-Model program ACTUALLY found:
  * Sterile neutrino (2016 PRL, ~100k events): BLANK -- 99% certainty the
    eV-mass sterile hinted by LSND/Daya Bay does not exist.
  * Extra dimensions / SM copies (Sep 2026, arXiv:2608.29746, 11 yr tracks,
    submitted PRD): NO evidence; ADD radius R < 0.17 micrometers (99% CL);
    mirror-copy models need several hundred copies to stay hidden.
  * ANITA "parallel universe" headlines: tabloid reading of anomalous
    upgoing events; standard-physics explanations not excluded, no claim
    by IceCube of parallel universes.

Why this does not prove parallel universes, and does not validate our toy:
  * Different physics: IceCube tests ADD-type compactified dims (micron
    scale, neutrino-oscillation matter effects) and sterile/mirror states.
    Our bulk.py is an RS-style warped-gravity toy (exponential screen
    k_warp, brane separation z_sep) with NO neutrino sector at all.
  * Different scales: our code units are scale-free (config.config_code_units:
    L=1, M=1 arbitrary; "1 time unit ~ dynamical time"). z_sep=0.3 code units
    has no meter mapping, so R<0.17 um cannot confirm or kill it -- the toy
    makes no meter-scale prediction to test. That is precisely why it cannot
    be evidence for reality.
  * Nulls are constraints, not discoveries: IceCube's BSM legacy so far is
    shrinking the allowed box, exactly the discipline our null-test
    instrument imitates (PM correlation correctly NOT detected).

This module just prints the check + returns the numbers for instrument.py.
"""

from __future__ import annotations


NOBEL = {
    "year": 2026,
    "laureate": "Francis Halzen",
    "citation": ("for decisive contributions to the IceCube Neutrino Observatory "
                 "and the discovery of high-energy neutrinos of astrophysical origin"),
    "source": "https://www.nobelprize.org/prizes/physics/2026/press-release/",
}

ICECUBE_BSM = {
    "sterile_2016": {"result": "no signal", "exclusion": "99% CL vs eV-mass sterile",
                     "ref": "Phys. Rev. Lett. 2016-08-08 (IceCube, ~100k atm. neutrinos)"},
    "extra_dims_2026": {"result": "no signal",
                        "ADD_radius_limit_um": 0.17,
                        "level": "99% CL",
                        "ref": "arXiv:2608.29746 (11 yr track events, submitted PRD)"},
}


def scale_map(box_meters: float, toy_z_sep=0.3, toy_k_warp=3.0) -> dict:
    """Map code units to meters given an assumed box size (honest mismatch demo)."""
    return {"box_m": box_meters, "z_sep_m": toy_z_sep * box_meters,
            "warp_length_m": box_meters / toy_k_warp,
            "icecube_bound_m": 1.7e-07}


def check(toy_z_sep=0.3, toy_k_warp=3.0) -> dict:
    print(f"Nobel Physics 2026: {NOBEL['laureate']} -- {NOBEL['citation']}")
    print(f"  source: {NOBEL['source']}")
    print("IceCube BSM: sterile search BLANK (99% CL exclusion, 2016 PRL); "
          f"extra dims R < {ICECUBE_BSM['extra_dims_2026']['ADD_radius_limit_um']} um "
          "(99% CL, arXiv:2608.29746). No parallel-universe detection.")
    print(f"Toy working point: z_sep={toy_z_sep} code units, k_warp={toy_k_warp}/code unit.")
    print("Mapping to meters: NONE (code units scale-free) -> IceCube bound is "
          "non-applicable to the toy; toy predicts no neutrino signal. "
          "To become testable it needs a physical scale + neutrino sector, which it lacks.")
    return {"nobel": NOBEL, "bsm": ICECUBE_BSM,
            "toy_point": {"z_sep": toy_z_sep, "k_warp": toy_k_warp,
                          "physical_mapping": None,
                          "icecube_applicable": False},
            "proof_of_parallel_universe": False}


if __name__ == "__main__":
    import json
    print(json.dumps(check(), indent=2))
