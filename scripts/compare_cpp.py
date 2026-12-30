#!/usr/bin/env python3
"""Compare independent ISO C++17 cross-check output against Python/Arb/mpmath JSON results."""

from __future__ import annotations

import json
import pathlib
import sys

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def main() -> None:
    cpp = json.loads(sys.stdin.read())
    t1 = json.loads((DATA / "results_t1.json").read_text())
    t2 = json.loads((DATA / "results_t2.json").read_text())
    t3 = json.loads((DATA / "results_t3.json").read_text())
    t4 = json.loads((DATA / "results_t4.json").read_text())
    t5 = json.loads((DATA / "results_t5.json").read_text())

    # T1 diffs
    d_t1 = max(
        abs(cpp["t1_qubit1_Rstar"] - float(t1["arb_80dps_qubit_benchmarks"]["qubit1_Rstar_exact"])),
        abs(cpp["t1_qubit2_Rstar"] - float(t1["arb_80dps_qubit_benchmarks"]["qubit2_Rstar_exact"])),
        abs(cpp["t1_qubit2_C_exact"] - float(t1["arb_80dps_qubit_benchmarks"]["qubit2_C_exact_80dps"])),
        abs(cpp["t1_qutrit_max_g_err"]),
    )
    assert d_t1 < 1e-12, f"T1 mismatch: {d_t1}"

    # T2 diffs
    b50 = [r for r in t2["binomial_asymmetry_table"] if r["n"] == 50][0]
    b100 = [r for r in t2["binomial_asymmetry_table"] if r["n"] == 100][0]
    d_t2 = max(
        abs(cpp["t2_binom_H_50"] - float(b50["A_global_nats"])),
        abs(cpp["t2_binom_H_100"] - float(b100["A_global_nats"])),
        abs(cpp["t2_C_p1_log3"] - float(t2["second_law_violation_Phi_p1_beta1_Delta_log3"]["C_exact"])),
    )
    assert d_t2 < 1e-12, f"T2 mismatch: {d_t2}"

    # T3 diffs
    l10 = [r for r in t3["discrete_gaussian_ladder_80dps"] if r["n"] == 10 and r["V"] == 400][0]
    l40 = [r for r in t3["discrete_gaussian_ladder_80dps"] if r["n"] == 40 and r["V"] == 1600][0]
    chi20 = [r for r in t3["hubbard_stratonovich_and_poisson"]["hs_chi2_table"] if r["k"] == 20][0]
    d_t3 = max(
        abs(cpp["t3_n10_V400_delta_k"] - float(l10["delta_k_80dps"])),
        abs(cpp["t3_n10_V400_one_minus_ov"] - float(l10["one_minus_ov_80dps"])),
        abs(cpp["t3_n40_V1600_delta_k"] - float(l40["delta_k_80dps"])),
        abs(cpp["t3_n40_V1600_one_minus_ov"] - float(l40["one_minus_ov_80dps"])),
        abs(cpp["t3_chi2_k20_V400"] - float(chi20["chi2_hs"])) / max(1e-30, float(chi20["chi2_hs"])),
        abs(cpp["t3_c1_qhalf"] - float(t3["lower_bound_constants_80dps"]["c1_qhalf_conservative"])),
    )
    # Note relative chi2 tolerance ~ 1e-5 because 4000-pt trapezoid vs 100-pt GH on 2.6e-9
    assert d_t3 < 1e-5, f"T3 mismatch: {d_t3}"
    d_t3_ladder = max(
        abs(cpp["t3_n10_V400_delta_k"] - float(l10["delta_k_80dps"])),
        abs(cpp["t3_n10_V400_one_minus_ov"] - float(l10["one_minus_ov_80dps"])),
        abs(cpp["t3_n40_V1600_delta_k"] - float(l40["delta_k_80dps"])),
        abs(cpp["t3_n40_V1600_one_minus_ov"] - float(l40["one_minus_ov_80dps"])),
        abs(cpp["t3_c1_qhalf"] - float(t3["lower_bound_constants_80dps"]["c1_qhalf_conservative"])),
    )
    assert d_t3_ladder < 1e-11, f"T3 ladder mismatch: {d_t3_ladder}"

    # T4 diffs
    def find_t4(p: float, b: float, d: float) -> float:
        return float([r for r in t4["C_and_h_grid_80dps"] if r["p"] == p and r["beta"] == b and r["Delta"] == d][0]["C_exact_80dps"])

    d_t4 = max(
        abs(cpp["t4_C_05_1_1"] - find_t4(0.5, 1.0, 1.0)),
        abs(cpp["t4_C_08_1_2"] - find_t4(0.8, 1.0, 2.0)),
        abs(cpp["t4_C_10_05_1"] - find_t4(1.0, 0.5, 1.0)),
        abs(cpp["t4_lb_coeff"] - float(t4["protocol_and_lower_bound"]["chebyshev_lower_bound_coeff_pi2_over_144"])),
    )
    assert d_t4 < 1e-12, f"T4 mismatch: {d_t4}"

    # T5 diffs
    g05 = [r for r in t5["x_amplitude_damping_analysis"]["positivity_grid_80dps"] if r["gamma"] == 0.5][0]
    s2 = [s for s in g05["samples"] if s["u"] == 2.0][0]
    d_t5 = abs(cpp["t5_xamp_g05_u2_eig_min"] - float(s2["eig_min"]))
    assert d_t5 < 1e-10, f"T5 mismatch: {d_t5}"

    print(f"CPP17_CROSSCHECK_OK T1={d_t1:.2e} T2={d_t2:.2e} T3_lad={d_t3_ladder:.2e} T3_chi2_rel={abs(cpp['t3_chi2_k20_V400'] - float(chi20['chi2_hs']))/float(chi20['chi2_hs']):.2e} T4={d_t4:.2e} T5={d_t5:.2e}")


if __name__ == "__main__":
    main()
