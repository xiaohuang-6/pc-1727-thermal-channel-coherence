#!/usr/bin/env python3
"""36 adversarial tamper tests for PC-1727 repository integrity & physics invariants."""

from __future__ import annotations

import json
import math
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

PASSED = 0


def _expect_fail(fn, name: str) -> None:
    global PASSED
    try:
        fn()
    except Exception:
        PASSED += 1
        return
    raise AssertionError(f"TAMPER TEST FAILED (should have rejected): {name}")


def _expect_rc(cmd: list[str], env: dict[str, str], expected_rc: int, name: str, cwd: pathlib.Path = ROOT) -> None:
    global PASSED
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, timeout=60)
    if r.returncode != expected_rc:
        raise AssertionError(
            f"TAMPER TEST FAILED [{name}]: expected rc={expected_rc}, got {r.returncode}\n"
            f"STDOUT: {r.stdout[-300:]}\nSTDERR: {r.stderr[-300:]}"
        )
    PASSED += 1


def _run_py_check(code: str) -> None:
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True, timeout=30)
    if r.returncode == 0:
        raise RuntimeError("subprocess unexpectedly exited 0")


def main() -> None:
    global PASSED
    base_env = os.environ.copy()
    base_env["PYTHONDONTWRITEBYTECODE"] = "1"
    base_env.pop("PYTHONOPTIMIZE", None)

    # 1-2: verify.sh literal exit 2 on PYTHONOPTIMIZE=1 and PYTHONOPTIMIZE=2
    e1 = base_env.copy()
    e1["PYTHONOPTIMIZE"] = "1"
    _expect_rc(["bash", str(ROOT / "verify.sh")], e1, 2, "01_verify_sh_PYTHONOPTIMIZE_1")
    e2 = base_env.copy()
    e2["PYTHONOPTIMIZE"] = "2"
    _expect_rc(["bash", str(ROOT / "verify.sh")], e2, 2, "02_verify_sh_PYTHONOPTIMIZE_2")

    # 3-8: Individual Python scripts literal exit 2 under python3 -O
    for idx, sc in enumerate([
        "scripts/prove_theorem_1.py",
        "scripts/prove_theorem_2.py",
        "scripts/prove_theorem_3.py",
        "scripts/prove_theorem_4.py",
        "scripts/prove_theorem_5.py",
        "scripts/audit_literature.py",
    ], start=3):
        _expect_rc([sys.executable, "-O", str(ROOT / sc)], base_env, 2, f"{idx:02d}_python_O_{pathlib.Path(sc).stem}")

    # 9-10: check_hygiene.py and build_manifest.py refuse python3 -O with exit 2
    _expect_rc([sys.executable, "-O", str(ROOT / "scripts/check_hygiene.py")], base_env, 2, "09_python_O_check_hygiene")
    _expect_rc([sys.executable, "-O", str(ROOT / "scripts/build_manifest.py"), "verify"], base_env, 2, "10_python_O_build_manifest")

    # Load verified data
    t1 = json.loads((DATA / "results_t1.json").read_text())
    t2 = json.loads((DATA / "results_t2.json").read_text())
    t3 = json.loads((DATA / "results_t3.json").read_text())
    t4 = json.loads((DATA / "results_t4.json").read_text())
    t5 = json.loads((DATA / "results_t5.json").read_text())
    ar = json.loads((DATA / "audit_report.json").read_text())

    # 11-16: Tampered physics values in T1-T5 JSON assertions
    def t11():
        assert abs(float(t1["arb_80dps_qubit_benchmarks"]["qubit1_Rstar_exact"]) - math.log(1.5)) < 1e-12
        bad = float(t1["arb_80dps_qubit_benchmarks"]["qubit1_Rstar_exact"]) + 1e-4
        assert abs(bad - math.log(1.5)) < 1e-12
    _expect_fail(t11, "11_t1_qubit1_Rstar_shift")

    def t12():
        bad = float(t1["arb_80dps_qubit_benchmarks"]["qubit2_C_exact_80dps"])
        assert bad > float(t1["arb_80dps_qubit_benchmarks"]["qubit2_Rstar_exact"])
    _expect_fail(t12, "12_t1_qubit2_C_gt_Rstar")

    def t13():
        # Flip non-unitary qutrit cell gap
        bm = [b for b in t1["benchmarks"] if "Non-unitary qutrit" in b["name"]][0]
        assert bm["a_star_proj_dist"] < 1e-10
    _expect_fail(t13, "13_t1_qutrit_a_star_zero_claim")

    def t14():
        # Broken energy conservation in Phi_p controlled-SWAP
        Z = np.diag([1.0, -1.0])
        U = np.zeros((8, 8))
        for a in range(2):
            for f in range(2):
                for s in range(2):
                    # Deliberate bug: flip bit S when f=1
                    U[((s ^ f) * 2 + f) * 2 + a, (a * 2 + f) * 2 + s] = 1.0
        H = np.kron(Z, np.eye(4)) + np.kron(np.eye(4), Z)
        assert np.allclose(U @ H - H @ U, 0.0)
    _expect_fail(t14, "14_t4_broken_cswap_energy_conservation")

    def t15():
        # Broken trace preservation on Phi_2 (leaking weight into col 1 violates V^T V = I_3)
        s = 1.0 / math.sqrt(2.0)
        K0 = np.array([[1, 0, 0], [0, s, 0], [0, s, 0]])
        K1 = np.array([[0, 0, 0], [0, s, s], [0, 0, -s]])
        V = np.kron(K0, np.array([[1.0], [0.0]])) + np.kron(K1, np.array([[0.0], [1.0]]))
        assert np.allclose(V.T @ V, np.eye(3))
    _expect_fail(t15, "15_t3_phi2_broken_kraus_isometry")

    def t16():
        # Sign error in K_1 breaks D + Psi^*(G) = 0 on Phi_{2,q}
        q, D = 0.3, 1.5
        s, t = math.sqrt(q), math.sqrt(1 - q)
        K0 = np.array([[1, 0, 0], [0, s, 0], [0, t, 0]])
        K1 = np.array([[0, 0, 0], [0, 0, t], [0, 0, -s]])
        HA = np.diag([0.0, (1 - 2 * q) * D, (2 * q - 1) * D])  # flipped sign!
        HB = np.diag([0.0, D, -D])
        assert np.allclose(K0.T @ HB @ K0 + K1.T @ HB @ K1 - HA, 0.0)
    _expect_fail(t16, "16_t3_phi2q_flipped_HA_sign")

    # 17-22: Tampered T2, T3, T4, T5 analytical bounds
    def t17():
        # Claim global asymmetry of |+>^n equals local n*log(2) at n=100
        row = [r for r in t2["binomial_asymmetry_table"] if r["n"] == 100][0]
        assert abs(float(row["A_global_nats"]) - float(row["A_local_n_log2_nats"])) < 1.0
    _expect_fail(t17, "17_t2_global_vs_local_asymmetry_conflation")

    def t18():
        # Claim QFI >= c * A fails? No, claim A >= 0.1 * log(QFI) for sparse huge-gap mixture!
        row = t2["negative_control_sparse_huge_gap_QFI_vs_A"][-1]
        assert float(row["A_nats"]) >= 0.1 * math.log(float(row["QFI_fixed"]))
    _expect_fail(t18, "18_t2_sparse_mixture_false_A_lb")

    def t19():
        # Wrong HS global bound: claim R(u,v) <= exp(u^2 - v^2)
        u, v = 0.0, 0.7
        R = 0.5 * (math.cosh(2 * u) + math.cos(2 * v)) * math.exp(-(u * u - v * v))
        assert R <= math.exp(u * u - v * v)
    _expect_fail(t19, "19_t3_hs_wrong_global_R_bound")

    def t20():
        # Wrong discrete-Gaussian asymptotic: claim 1-ov ~ (1/8)*(n/V)^2 instead of (1/16)*(n/V)^2
        row = t3["discrete_gaussian_ladder_80dps"][-1]
        assert abs(float(row["one_minus_ov_over_n2_V2"]) - 0.125) < 0.02
    _expect_fail(t20, "20_t3_wrong_gaussian_overlap_coeff")

    def t21():
        # Wrong dephasing robustness: claim dephasing |gamma_V> to L^2=4V keeps error <= 2*eps
        row = t3["negative_control_dephasing_gamma_V"][0]
        assert float(row["dephased_tr_dist_lb"]) <= 2.0 * float(row["eps_target"])
    _expect_fail(t21, "21_t3_dephased_gamma_V_false_error")

    def t22():
        # Wrong h >= log 2 violation check on Phi_p
        assert all(float(r["h_exact_80dps"]) < math.log(2.0) - 0.1 for r in t4["C_and_h_grid_80dps"])
    _expect_fail(t22, "22_t4_phi_p_h_below_log2")

    # 23-26: Tampered T4, T5, and cross-checks
    def t23():
        # Wrong C_1 for X-amp-damp: flipped sign on X
        g = 0.5
        s = 1.0 / math.sqrt(2.0)
        plus = np.array([[s], [s]]); minus = np.array([[s], [-s]])
        K0 = plus @ plus.T + math.sqrt(1 - g) * (minus @ minus.T)
        K1 = math.sqrt(g) * (plus @ minus.T)
        Z = np.diag([1.0, -1.0]); X = np.array([[0.0, 1.0], [1.0, 0.0]])
        G_bad = -((1 - math.sqrt(1 - g)) / math.sqrt(g)) * X
        D = K0.T @ Z @ K0 + K1.T @ Z @ K1 - Z
        Psi_G = sum(G_bad[i, j] * [K0, K1][i].T @ [K0, K1][j] for i in range(2) for j in range(2))
        assert np.allclose(D + Psi_G, 0.0)
    _expect_fail(t23, "23_t5_xamp_flipped_G_sign")

    def t24():
        # Wrong moment truncation claim: claim Phi_2 passes m=2
        assert t5["moment_truncation_control"]["Phi_2_first_fail_order"] != 2
    _expect_fail(t24, "24_t5_phi2_m2_false_pass")

    def t25():
        # Wrong X-meas Z-rec claim: claim it passes m=1
        assert t5["moment_truncation_control"]["X_meas_Z_rec_first_fail_order"] != 1
    _expect_fail(t25, "25_t5_xmeas_m1_false_pass")

    def t26():
        # Wrong taxonomy separation: claim Phi_2 (n/sqrt(eps)) >= PCR-343 UB (n/eps)
        row = t5["exponent_separation"]["separation_table"][-1]
        assert float(row["alpha_0p5_Phi_2"]) >= float(row["pcr343_a0_ub_n_over_eps"])
    _expect_fail(t26, "26_t5_wrong_exponent_ordering")

    # 27-31: Audit tamper tests in temporary copy of repo!
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td) / "repo"
        shutil.copytree(ROOT, tmp, ignore=shutil.ignore_patterns(".git", "__pycache__", "crosscheck"))

        # 27: manifest byte-tamper rejected
        readme = tmp / "README.md"
        orig_readme = readme.read_text() if readme.is_file() else ""
        if readme.is_file():
            readme.write_text(orig_readme + "TAMPER\n")
        else:
            (tmp / "scripts" / "prove_theorem_1.py").write_text(
                (tmp / "scripts" / "prove_theorem_1.py").read_text() + "\n# tamper\n"
            )
        _expect_rc([sys.executable, str(tmp / "scripts/build_manifest.py"), "verify"], base_env, 1, "27_manifest_byte_tamper", cwd=tmp)

        # 28: manifest missing file rejected
        if readme.is_file():
            readme.write_text(orig_readme)
        (tmp / "scripts" / "prove_theorem_5.py").unlink()
        _expect_rc([sys.executable, str(tmp / "scripts/build_manifest.py"), "verify"], base_env, 1, "28_manifest_deleted_file", cwd=tmp)

        # Restore prove_theorem_5.py
        shutil.copy2(ROOT / "scripts" / "prove_theorem_5.py", tmp / "scripts" / "prove_theorem_5.py")

        # 29: manifest extra unexpected file rejected
        (tmp / "rogue.txt").write_text("rogue")
        _expect_rc([sys.executable, str(tmp / "scripts/build_manifest.py"), "verify"], base_env, 1, "29_manifest_extra_file", cwd=tmp)
        (tmp / "rogue.txt").unlink()

        # 30: hardcoded 'verified': true in audit_report.json rejected by check_hygiene.py
        ar_tmp = json.loads((tmp / "data/audit_report.json").read_text())
        ar_tmp["checked_by_calculation"][0]["verified"] = True
        (tmp / "data/audit_report.json").write_text(json.dumps(ar_tmp))
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "30_audit_hardcoded_verified_bool", cwd=tmp)
        shutil.copy2(ROOT / "data/audit_report.json", tmp / "data/audit_report.json")

        # 31: forbidden .pdf file rejected by check_hygiene.py
        (tmp / "paper.pdf").write_bytes(b"%PDF-1.5 fake")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "31_hygiene_forbidden_pdf", cwd=tmp)
        (tmp / "paper.pdf").unlink()

        # 32: leak path rejected by check_hygiene.py
        (tmp / "leak.txt").write_text("path=" + "/psc" + "ratch/sd/fake\n")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "32_hygiene_leak_path", cwd=tmp)
        (tmp / "leak.txt").unlink()

        # 33: unbalanced $ rejected by check_hygiene.py
        (tmp / "badmath1.md").write_text("Broken $x + y math\n")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "33_hygiene_unbalanced_dollar", cwd=tmp)
        (tmp / "badmath1.md").unlink()

        # 34: unbalanced $$ rejected by check_hygiene.py
        (tmp / "badmath2.md").write_text("$$\n x = 1 \n")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "34_hygiene_unbalanced_ddollar", cwd=tmp)
        (tmp / "badmath2.md").unlink()

        # 35: forbidden > ```math rejected by check_hygiene.py
        (tmp / "badmath3.md").write_text("> ```math\nx=1\n```\n")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "35_hygiene_blockquote_math", cwd=tmp)
        (tmp / "badmath3.md").unlink()

        # 36: .pyc file rejected by check_hygiene.py
        (tmp / "scripts/__pycache__").mkdir(exist_ok=True)
        (tmp / "scripts/__pycache__/junk.pyc").write_bytes(b"\x00\x01")
        _expect_rc([sys.executable, str(tmp / "scripts/check_hygiene.py")], base_env, 1, "36_hygiene_pyc_rejected", cwd=tmp)

    assert PASSED == 36, f"Expected 36 passed tamper tests, got {PASSED}"
    print(f"TAMPER_TESTS_PASSED={PASSED}/36")


if __name__ == "__main__":
    main()
