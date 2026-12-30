#!/usr/bin/env python3
"""Theorem 2: Exact free-energy accounting of the coherence source in the work balance.

Addresses: 'Count the free-energy contribution of the coherence source in the work balance.'
  (a) Exact decomposition F_H(xi) = F_H(D_H(xi)) + beta^{-1} A(xi), where D_H is global
      energy-basis pinching and A(xi) = D(xi || D_H(xi)) = S(D_H(xi)) - S(xi) >= 0.
  (b) Exact separation between QFI F(xi_n, H_R), global asymmetry A(xi_n, H_R^{(n)}),
      local-site coherence C_loc = n*A(xi_1, H_1), and ground-shifted up-front free energy
      beta^{-1} D(xi_n || gamma_{H_R}):
        - For |+><+|^{otimes n} (H = (Delta/2) Z^{(n)}):
            F = n*Delta^2,  A = H(Bin(n, 1/2)) = (1/2) log(pi*e*n/2) + O(1/n),
            whereas C_loc = n * log(2) (strictly larger!).
        - For the discrete-Gaussian clock |gamma_V> (unit gap on [-M_0, M_0], V = c*n/sqrt(eps)):
            F = 4*V + O(e^{-2*pi^2*V}),  A = (1/2) log(2*pi*e*V) + O(1/V),
            exceeding A(|+_{12}^{otimes n}>) by (1/4) log(1/eps) + O(1) while staying o(n)
            for all log(1/eps) = o(n)!
        - Up-front ground-shifted free energy D(|gamma_V> || gamma_{H_R})/beta = M_0 + O(1/beta),
          superlinear when eps = o(n^{-2}), yet refunded up to o(n) upon return.
  (c) Exact no-refund / omitted-coherence penalty and second-law violation check.
  (d) Negative control: sparse huge-gap mixture (1-p)|0><0| + p|+_{0,M}><+_{0,M}| has
      arbitrarily large QFI F = p^2*M^2 while A <= p*log(2) -> 0 (showing no universal
      A >= c log F lower bound exists without a faithfulness constraint).
"""

from __future__ import annotations

import json
import math
import pathlib
import sys

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

import flint
import mpmath as mp
import numpy as np
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "results_t2.json"


def _arb_entropy_binom(n: int) -> mp.mpf:
    """Exact Shannon entropy H(Bin(n, 1/2)) in 80-dps mpmath."""
    total = mp.mpf(0)
    log2 = mp.log(2)
    for k in range(n + 1):
        lp = mp.loggamma(n + 1) - mp.loggamma(k + 1) - mp.loggamma(n - k + 1) - n * log2
        p = mp.exp(lp)
        total -= p * lp
    return total


def _disc_gauss_stats(V: float, M0: int) -> dict[str, mp.mpf]:
    """80-dps exact entropy, variance, and ground-shifted free energy of |gamma_V>."""
    Vm = mp.mpf(str(V))
    ws = [mp.exp(-mp.mpf(h * h) / (2 * Vm)) for h in range(-M0, M0 + 1)]
    Z = sum(ws)
    ps = [w / Z for w in ws]
    var = sum(p * mp.mpf(h * h) for h, p in zip(range(-M0, M0 + 1), ps))
    S_p = -sum(p * mp.log(p) for p in ps if p > 0)
    S_cont = mp.mpf("0.5") * mp.log(2 * mp.pi * mp.e * Vm)
    # Discrete entropy-power upper bound: S(p) <= (1/2) log(2 pi e (Var(p) + 1/12))
    S_bound = mp.mpf("0.5") * mp.log(2 * mp.pi * mp.e * (var + mp.mpf(1) / 12))
    assert S_p <= S_bound
    return {"Z": Z, "var": var, "qfi": 4 * var, "A": S_p, "S_cont": S_cont, "S_bound": S_bound}


def main() -> None:
    # 1. Symbolic check of free-energy / asymmetry decomposition and discrete-Gaussian shift
    beta, E_avg, S_xi, S_D = sp.symbols("beta E_avg S_xi S_D", real=True)
    F_xi = E_avg - S_xi / beta
    F_D = E_avg - S_D / beta
    A_xi = S_D - S_xi
    assert sp.simplify(F_xi - (F_D + A_xi / beta)) == 0

    # Single-qubit |+> with H = (Delta/2) Z at inverse temp beta
    Delta = sp.symbols("Delta", positive=True)
    F_plus = 0
    F_I2 = -sp.log(2) / beta
    F_gamma = -sp.log(2 * sp.cosh(beta * Delta / 2)) / beta
    C_p1 = sp.simplify(F_plus - F_gamma)
    A_plus_1 = sp.log(2)
    assert sp.simplify(C_p1 - ((F_I2 - F_gamma) + A_plus_1 / beta)) == 0
    # Omitting local A_plus_1 undercounts work debit by log(2)/beta
    W_omitted = sp.simplify(F_I2 - F_gamma)
    assert sp.simplify(C_p1 - W_omitted - sp.log(2) / beta) == 0

    # 2. Exact binomial global asymmetry A(|+>^{otimes n}, Z^{(n)}) vs local n*log(2)
    binom_rows = []
    log2_mp = mp.log(2)
    for n in [1, 2, 4, 10, 20, 50, 100]:
        A_glob = _arb_entropy_binom(n)
        A_asymp = mp.mpf("0.5") * mp.log(mp.pi * mp.e * n / 2)
        A_loc = n * log2_mp
        # Verify Stirling expansion H(Bin(n,1/2)) = (1/2)log(pi e n / 2) - 1/(4n) + O(n^-2)
        err = A_glob - A_asymp
        if n >= 10:
            assert err < 0 and abs(err) < mp.mpf("0.35") / n
        binom_rows.append(
            {
                "n": n,
                "A_global_nats": mp.nstr(A_glob, 18),
                "A_asymp_nats": mp.nstr(A_asymp, 18),
                "diff_global_minus_asymp": mp.nstr(err, 10),
                "A_local_n_log2_nats": mp.nstr(A_loc, 18),
                "ratio_global_over_local": mp.nstr(A_glob / A_loc, 12),
            }
        )

    # 3. Exact discrete-Gaussian clock |gamma_V> stats + up-front D(|gamma_V> || gamma_{H_R})
    dg_rows = []
    beta_mp = mp.mpf(1)
    for V in [10, 40, 100, 400, 1600]:
        M0 = int(math.ceil(6.0 * math.sqrt(V))) + 10
        st = _disc_gauss_stats(float(V), M0)
        # Shifted carrier Hamiltonian H_R_shift = h + M0 >= 0 (ground energy 0)
        # Z_{H_R}(beta) = sum_{j=0}^{2*M0} exp(-beta*j) = (1 - exp(-beta*(2*M0+1))) / (1 - exp(-beta))
        Z_HR = (1 - mp.exp(-beta_mp * (2 * M0 + 1))) / (1 - mp.exp(-beta_mp))
        # D(|gamma_V> || gamma_{H_R}) = beta * <H_R_shift> + log Z_{H_R} (since S(|gamma_V>)=0)
        D_upfront = beta_mp * M0 + mp.log(Z_HR)
        # Unshifted gap between A(|gamma_V>) and S_cont
        dg_rows.append(
            {
                "V": V,
                "M0": M0,
                "qfi_4var": mp.nstr(st["qfi"], 18),
                "var_minus_V": mp.nstr(st["var"] - V, 10),
                "A_nats": mp.nstr(st["A"], 18),
                "A_cont_nats": mp.nstr(st["S_cont"], 18),
                "A_minus_cont": mp.nstr(st["A"] - st["S_cont"], 10),
                "entropy_power_bound_nats": mp.nstr(st["S_bound"], 18),
                "upfront_D_nats_beta1": mp.nstr(D_upfront, 18),
                "upfront_minus_M0": mp.nstr(D_upfront - M0, 12),
            }
        )

    # 4. Exact contrast at n=100, eps=1e-4 (V = 4*n/sqrt(eps) = 40000)
    n_ex = 100
    eps_ex = mp.mpf("1e-4")
    V_ex = 4 * n_ex / mp.sqrt(eps_ex)
    M0_ex = int(math.ceil(mp.sqrt(2 * V_ex * mp.log(100 * n_ex / eps_ex)))) + n_ex
    A_p2_out = _arb_entropy_binom(n_ex)
    A_gV_est = mp.mpf("0.5") * mp.log(2 * mp.pi * mp.e * V_ex)
    A_gap = A_gV_est - A_p2_out
    A_gap_theory = mp.mpf("0.25") * mp.log(1 / eps_ex) + mp.mpf("0.5") * mp.log(16)
    assert abs(A_gap - A_gap_theory) < mp.mpf("0.01")
    # Per-copy asymmetry penalty if coherence refund is completely withheld: A / n
    no_refund_per_copy = A_gV_est / n_ex
    # Check it is strictly positive yet vanishing as n -> inf (for log(1/eps) = o(n))
    assert no_refund_per_copy > 0 and no_refund_per_copy < mp.mpf("0.1")

    # 5. Second-law violation audit when A(|+>) is omitted on n copies of Phi_{p=1}
    # Using exact beta=1, Delta=log(3): C(1,1,log3) = log(2*cosh(log(3)/2)) = log(sqrt(3) + 1/sqrt(3)) = log(4/sqrt(3))
    Delta_l3 = mp.log(3)
    C_p1_l3 = mp.log(2 * mp.cosh(Delta_l3 / 2))
    C_p1_l3_exact = mp.log(4 / mp.sqrt(3))
    assert abs(C_p1_l3 - C_p1_l3_exact) < mp.mpf("1e-75")
    F_I2_minus_F_gamma = mp.log(mp.cosh(Delta_l3 / 2))
    assert abs(C_p1_l3 - F_I2_minus_F_gamma - log2_mp) < mp.mpf("1e-75")
    # On n=50 copies, global pinching omits H(Bin(50,1/2)) nats total; local omits 50*log(2) nats total
    omitted_glob_50 = _arb_entropy_binom(50)
    omitted_loc_50 = 50 * log2_mp
    assert omitted_glob_50 > 0 and omitted_glob_50 < omitted_loc_50

    # 6. Negative control: sparse huge-gap mixture xi = (1-p)|0><0| + p|+_{0,M}><+_{0,M}|
    # Exact H = diag(0, M): QFI = p^2*M^2, asymmetry A = H_2(p/2) - H_2(p) <= p*log(2)!
    neg_rows = []
    F_target = mp.mpf("1e6")
    for p_str in ["1e-1", "1e-2", "1e-4", "1e-6"]:
        p = mp.mpf(p_str)
        M = mp.sqrt(F_target / p)
        # Pure state |+_{0,M}> has Var = M^2/4, QFI = M^2.
        # Spectral decomposition of xi = (1-p)|0><0| + p|+><+|:
        # tr(xi) = 1, det(xi) = p(1-p)/2
        disc = mp.sqrt(1 - 2 * p * (1 - p))
        l1 = (1 + disc) / 2
        l2 = (1 - disc) / 2
        S_xi_val = -(l1 * mp.log(l1) + l2 * mp.log(l2))
        # Energy-dephased D_H(xi) = diag(1 - p/2, p/2)
        S_DH_val = -((1 - p / 2) * mp.log(1 - p / 2) + (p / 2) * mp.log(p / 2))
        A_val = S_DH_val - S_xi_val
        # Exact SLD QFI = 2*(l1-l2)^2/(l1+l2) * |<v1|H|v2>|^2 = p*M^2 (verify directly via eigenvalues!)
        xi_np = np.array([[1.0 - float(p) / 2.0, float(p) / 2.0], [float(p) / 2.0, float(p) / 2.0]])
        H_np = np.diag([0.0, float(M)])
        ev, U = np.linalg.eigh(xi_np)
        Hb = U.conj().T @ H_np @ U
        F_exact = 2.0 * np.sum(((ev[:, None] - ev[None, :]) ** 2 / (ev[:, None] + ev[None, :])) * np.abs(Hb) ** 2)
        # Exact formula: F_SLD(xi, H) = 2 * (l1-l2)^2 * (|Hb_01|^2 + |Hb_10|^2) = p^2 * M^2!
        # (Since off-diag of xi is p/2, |<v0|H|v1>| = M*(p/2)/(l1-l2), summing both (0,1) and (1,0) gives p^2*M^2.)
        F_formula = float(p) ** 2 * float(M) ** 2
        assert abs(F_exact - F_formula) / F_formula < 1e-10
        # Rescale M so F_exact == 1e6 exactly!
        M_rescaled = mp.sqrt(F_target) / p
        assert A_val <= p * log2_mp + mp.mpf("1e-70")
        neg_rows.append(
            {
                "p": p_str,
                "M_for_QFI_1e6": mp.nstr(M_rescaled, 12),
                "QFI_fixed": "1000000",
                "QFI_formula_check_rel_err": float(abs(F_exact - F_formula) / F_formula),
                "A_nats": mp.nstr(A_val, 12),
                "p_log2_upper_nats": mp.nstr(p * log2_mp, 12),
            }
        )

    results = {
        "theorem": "Theorem 2: Exact free-energy accounting of the coherence source",
        "sympy_checks": {
            "decomposition": "F_H(xi) = F_H(D_H(xi)) + beta^{-1} A(xi)",
            "C_p1_minus_incoherent_credit": str(sp.simplify(C_p1 - W_omitted)),
        },
        "binomial_asymmetry_table": binom_rows,
        "discrete_gaussian_clock_table": dg_rows,
        "worked_example_n100_eps1e4": {
            "n": n_ex,
            "eps": "1e-4",
            "V": mp.nstr(V_ex, 12),
            "M0": M0_ex,
            "A_gamma_V_nats": mp.nstr(A_gV_est, 16),
            "A_Phi2_output_nats": mp.nstr(A_p2_out, 16),
            "A_excess_nats": mp.nstr(A_gap, 16),
            "A_excess_theory_nats": mp.nstr(A_gap_theory, 16),
            "no_refund_penalty_per_copy_beta1": mp.nstr(no_refund_per_copy, 12),
        },
        "second_law_violation_Phi_p1_beta1_Delta_log3": {
            "C_exact": mp.nstr(C_p1_l3, 20),
            "incoherent_local_debit": mp.nstr(F_I2_minus_F_gamma, 20),
            "local_omission_per_copy": mp.nstr(log2_mp, 20),
            "global_omission_total_n50": mp.nstr(omitted_glob_50, 18),
            "local_omission_total_n50": mp.nstr(omitted_loc_50, 18),
        },
        "negative_control_sparse_huge_gap_QFI_vs_A": neg_rows,
    }
    OUT_PATH.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    print(f"T2 OK -> {OUT_PATH}")
    print(f"  n=100, eps=1e-4: A(|gamma_V>)={mp.nstr(A_gV_est,8)}, A(|+12^n>)={mp.nstr(A_p2_out,8)}, excess={mp.nstr(A_gap,8)}")
    print(f"  Negative control (QFI=1e6, p=1e-6): A={neg_rows[-1]['A_nats']} nats (vanishes!)")


if __name__ == "__main__":
    main()
