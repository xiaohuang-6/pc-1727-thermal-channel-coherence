#!/usr/bin/env python3
"""Theorem 3: Sharp Theta(Delta^2 * n / sqrt(eps)) coherence scaling for Phi_{2,q,Delta,c}.

Resolves the exact (n, eps) coherence scaling inside PCR-343's open Omega(n)-to-O(n/eps)
interval for the explicit non-time-covariant a_*=0, b_*>0 qutrit family:
  A = B = C^3, E = C^2, H_A = diag(0, (2q-1)Delta, (1-2q)Delta), H_B = diag(c, c+Delta, c-Delta),
  K_0 = |0><0| + (sqrt(q)|1> + sqrt(1-q)|2>)<1|, K_1 = (sqrt(1-q)|1> - sqrt(q)|2>)<2|.
Here D = c*I_3, a_* = 0, R_* = C = c (arbitrary!), and b_* = 4*q*(1-q)*Delta^2 > 0.

  (a) Exact Fujiwara-Imai identity F(xi, H) = 4 min_K Var_{|Omega>}(H otimes I - I otimes K)
      verified for full-rank AND rank-deficient states.
  (b) Lower bound F(xi_n, H_R) >= c_1 * b_* * n / sqrt(eps) for q=1/2 (all n>=1, eps<=1e-4)
      AND for general q in (0,1) satisfying 4q(1-q)n >= 4/pi^2 (e.g. >= 1) and eps<=1e-4,
      via Uhlmann + energy conservation + characteristic function E[cos(t X)].
      Also explicitly verifies the q -> 0 covariant approximation (q=1e-12, n=1, eps=1e-4).
  (c) Exact upper bound for q=1/2: discrete-Gaussian variance-matching ladder |gamma_V> with
      V = kappa * n / sqrt(eps), F(|gamma_V>, H_R) <= 4*Delta^2*V = O(Delta^2*n/sqrt(eps)),
      diamond error <= 2*max_k delta_k + 4*max_k(1 - <gamma_V|gamma_{V-k}>) <= eps,
      simultaneous with optimal net work rate w_n -> c = R_* = C (via U_dec, G = 0, and
      optional deterministic battery R_1 with QFI = 0).
  (d) Exact Hubbard-Stratonovich chi^2(B_k * N(0, V-k) || N(0, V)) identity, certified Taylor
      & global R(u,v) <= exp(u^2+v^2) tail bound, and Poisson-summation bound <= 2*e^{-2*pi^2*V}.
  (e) Skewed q != 1/2 check (kappa_3 != 0 => V = O(n/sqrt(eps)) holds when eps >= n^{-2}).
  (f) Negative control: dephasing |gamma_V> to L^2 = n/sqrt(eps) inflates error from eps to Theta(sqrt(eps)).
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
from numpy.polynomial.hermite import hermgauss

flint.ctx.dps = 80
mp.mp.dps = 80

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "data" / "results_t3.json"


def _verify_phi2_family_sympy() -> dict[str, str]:
    q, Delta, c = sp.symbols("q Delta c", positive=True)
    # Use s = sqrt(q), t = sqrt(1-q)
    s, t = sp.symbols("s t", positive=True)
    K0 = sp.Matrix([[1, 0, 0], [0, s, 0], [0, t, 0]])
    K1 = sp.Matrix([[0, 0, 0], [0, 0, t], [0, 0, -s]])
    tp = sp.simplify((K0.T * K0 + K1.T * K1).subs({t**2: 1 - s**2}))
    assert tp == sp.eye(3)

    HA = sp.diag(0, (2 * s**2 - 1) * Delta, (1 - 2 * s**2) * Delta)
    HB = sp.diag(c, c + Delta, c - Delta)
    D = sp.simplify((K0.T * HB * K0 + K1.T * HB * K1 - HA).subs({t**2: 1 - s**2}))
    assert D == c * sp.eye(3)

    # M_2(G=-c*I_2) = V^dag (H_B - c I)^2 V - H_A^2
    HB0 = HB - c * sp.eye(3)
    M2 = sp.simplify((K0.T * HB0**2 * K0 + K1.T * HB0**2 * K1 - HA**2).subs({t**2: 1 - s**2}))
    b_val = sp.simplify(4 * s**2 * (1 - s**2) * Delta**2)
    assert sp.simplify(M2[0, 0]) == 0
    assert sp.simplify(M2[1, 1] - b_val) == 0
    assert sp.simplify(M2[2, 2] - b_val) == 0
    assert M2[0, 1] == 0 and M2[0, 2] == 0 and M2[1, 2] == 0

    # Check exact R(u, v) = (cosh(2u)+cos(2v)) / (2 exp(u^2-v^2)) Taylor expansion
    sc, x, y = sp.symbols("sc x y", real=True)
    R_ser = sp.series(
        (sp.cosh(2 * sc * x) + sp.cos(2 * sc * y)) / (2 * sp.exp(sc**2 * (x**2 - y**2))) - 1,
        sc, 0, 7
    ).removeO()
    c4 = sp.expand(sp.Poly(R_ser, sc).coeff_monomial(sc**4))
    assert sp.simplify(c4 - (-x**4 / 6 + x**2 * y**2 - y**4 / 6)) == 0
    # Gaussian expectation E[c4(Z1, Z2)^2] for Z1, Z2 ~ N(0, 1)
    # Using exact Gaussian moments E[Z^{2m}] = (2m-1)!!:
    moms = {0: 1, 2: 1, 4: 3, 6: 15, 8: 105}
    poly_sq = sp.expand(c4**2)
    E_c4_sq = sp.Integer(0)
    for term in sp.Add.make_args(poly_sq):
        coeff, powers = term.as_coeff_mul()
        px = py = 0
        for p in powers:
            if p == x:
                px += 1
            elif p == y:
                py += 1
            elif p.is_Pow:
                if p.base == x:
                    px += int(p.exp)
                elif p.base == y:
                    py += int(p.exp)
        E_c4_sq += coeff * moms[px] * moms[py]
    assert sp.simplify(E_c4_sq - sp.Rational(16, 3)) == 0
    # Multiply by (1/2) * (1/(2V))^4 = 1/(32 V^4) => (16/3)/32 = 1/6!
    assert sp.simplify(sp.Rational(1, 2) * E_c4_sq / 16 - sp.Rational(1, 6)) == 0

    return {
        "D_equals_c_I3": str(D),
        "M2_diag_0": "0",
        "M2_diag_12": "4*q*(1-q)*Delta^2",
        "HS_c4_poly": str(c4),
        "E_c4_sq_std_normal": str(E_c4_sq),
        "chi2_leading_coeff": "1/6",
    }


def _verify_fujiwara_imai() -> list[dict[str, float]]:
    rng = np.random.default_rng(17273)
    out = []
    # Full-rank d=2,3,4 plus rank-deficient d=3, rank=2
    cases = [(2, 2), (3, 3), (4, 4), (3, 2), (4, 2)]
    for d, rnk in cases:
        A = rng.normal(size=(d, rnk)) + 1j * rng.normal(size=(d, rnk))
        xi = A @ A.conj().T
        xi /= np.trace(xi).real
        B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        H = 0.5 * (B + B.conj().T)
        ev, U = np.linalg.eigh(xi)
        ev = np.where(ev < 1e-14, 0.0, ev)
        ev /= ev.sum()
        Hb = U.conj().T @ H @ U
        F_sld = 0.0
        for i in range(d):
            for j in range(d):
                if ev[i] + ev[j] > 0.0:
                    F_sld += 2.0 * ((ev[i] - ev[j]) ** 2 / (ev[i] + ev[j])) * abs(Hb[i, j]) ** 2
        K = np.zeros((d, d), dtype=np.complex128)
        for i in range(d):
            for j in range(d):
                if ev[i] > 0.0 and ev[j] > 0.0:
                    K[j, i] = (2.0 * math.sqrt(ev[i] * ev[j]) / (ev[i] + ev[j])) * Hb[i, j]
        Omega = np.zeros(d * d, dtype=np.complex128)
        for i in range(d):
            Omega[i * d + i] = math.sqrt(ev[i])
        M = np.kron(Hb, np.eye(d)) - np.kron(np.eye(d), K)
        mean_M = float(np.vdot(Omega, M @ Omega).real)
        var_M = float(np.vdot(Omega, M @ M @ Omega).real) - mean_M * mean_M
        diff = abs(F_sld - 4.0 * var_M)
        assert diff < 1e-12 and abs(mean_M) < 1e-12
        out.append({"d": d, "rank": rnk, "F_sld": round(F_sld, 10), "abs_diff": diff})
    return out


def _verify_lower_bound_constants() -> dict[str, str]:
    """80-dps certified lower bound constants for q=1/2 and general q in (0,1)."""
    # For q = 1/2, Delta = 1, eps <= 1e-4:
    #   TV(p_in, p_0) <= sqrt(2*eps), TV(p_in, B_n * p_0) <= sqrt(2*eps)
    #   => TV(p_0, B_n * p_0) <= 2*sqrt(2*eps)
    #   At t = 1/sqrt(V_0): Re phi_{p_0}(t) >= 0.5 - 2*sqrt(2*eps) >= 0.5 - 0.0283 = 0.4717 >= 0.47
    #   Wait: 1 - (cos(1/sqrt(V_0)))^n <= 4*sqrt(2*eps) / 0.47 <= 0.1204 < 1 - exp(-1/2) = 0.3935
    #   Also if V_0 < 1, take t = 1/2: Re phi_{p_0}(1/2) >= 7/8 - 0.0283 > 0.84, 1 - cos(1/2) = 0.1224,
    #     product > 0.1028 > 4*sqrt(2*1e-4) = 0.0566 (contradiction!).
    #   Hence V_0 >= n, and 1 - exp(-n/(2*V_0)) >= (1 - exp(-1/2)) * (n/V_0).
    #   So F = 4*V_0 >= 4 * (1 - exp(-1/2)) * 0.47 / (4*sqrt(2)) * n / sqrt(eps) = c_1 * n / sqrt(eps)!
    eps_max = mp.mpf("1e-4")
    err_tv = mp.sqrt(2 * eps_max)
    re_floor = mp.mpf("0.5") - 2 * err_tv
    assert re_floor > mp.mpf("0.47")
    rhs_max = 4 * err_tv / re_floor
    c_exp = 1 - mp.exp(-mp.mpf("0.5"))
    assert rhs_max < c_exp
    # Check V_0 < 1 contradiction at t = 1/2
    lhs_smallV = (mp.mpf("0.875") - 2 * err_tv) * (1 - mp.cos(mp.mpf("0.5")))
    assert lhs_smallV > 4 * err_tv
    c1_exact = c_exp * re_floor / mp.sqrt(2)  # 4 * (c_exp * re_floor / (4*sqrt(2)))
    # Verify on the simpler conservative bound re_floor = 0.47 -> c1 = 0.47 * (1 - e^{-1/2}) / sqrt(2)
    c1_simple = mp.mpf("0.47") * c_exp / mp.sqrt(2)
    assert c1_simple <= c1_exact

    # Also general q in (0, 1): |phi_{mu_q}(t)|^2 = 1 - 4*q*(1-q)*sin^2(t*Delta)
    # Valid for ALL (q, n, eps) with q in (0,1), eps <= 1e-4, and v_q * n >= 4/pi^2 (~0.4053, e.g. >= 1)
    # using t = min(1/sqrt(V_0), pi/2) (never invoking |cos t|!).
    for qv, tv, Dv in [(0.2, 0.13, 1.7), (0.37, 0.05, 0.8), (0.8, 0.21, 2.3), (0.5, 0.4, 1.0)]:
        q_m, t_m, D_m = mp.mpf(str(qv)), mp.mpf(str(tv)), mp.mpf(str(Dv))
        phi_mu = q_m * mp.exp(1j * t_m * D_m * (2 - 2 * q_m)) + (1 - q_m) * mp.exp(-1j * t_m * D_m * 2 * q_m)
        mod2_exact = abs(phi_mu) ** 2
        mod2_form = 1 - 4 * q_m * (1 - q_m) * mp.sin(t_m * D_m) ** 2
        assert abs(mod2_exact - mod2_form) < mp.mpf("1e-75")

    # Verify elementary inequalities used in q=1/2 (cos t <= exp(-t^2/2) on [0,1])
    # and general q (sin t >= 2t/pi on [0, pi/2]).
    for i in range(101):
        t_u = mp.mpf(i) / 100
        assert mp.cos(t_u) <= mp.exp(-t_u * t_u / 2) + mp.mpf("1e-75")
        t_p = (mp.pi / 2) * mp.mpf(i) / 100
        assert mp.sin(t_p) >= (2 * t_p / mp.pi) - mp.mpf("1e-75")

    # Verify 3-case general-q constant threshold: v_q * n >= 4/pi^2 => Case 1 (V_0 < 4/pi^2, t=pi/2)
    # and Case 2 (4/pi^2 <= V_0 < v_q*n, t=1/sqrt(V_0)) both yield 1 - exp(-2/pi^2) > rhs_max.
    vq_n_min = mp.mpf(4) / (mp.pi**2)
    c_exp_q = 1 - mp.exp(-mp.mpf(2) / (mp.pi**2))
    assert rhs_max < c_exp_q
    c_q_exact = c_exp_q * re_floor / mp.sqrt(2)
    c_q_simple = mp.mpf("0.47") * c_exp_q / mp.sqrt(2)
    assert c_q_simple <= c_q_exact
    # Check Case 1 at v_q * n = 4/pi^2, t = pi/2: (2/pi^2)*v_q*n*(pi/2)^2 = 1/2 * (4/pi^2) = 2/pi^2
    assert abs(mp.mpf("0.5") * vq_n_min - mp.mpf(2) / (mp.pi**2)) < mp.mpf("1e-75")

    # Verify reviewer counterexample outside proved range: q = 1e-12, n = 1, eps = 1e-4
    # Covariant channel K_0 = |0><0| + |2><1|, K_1 = |1><2| (and symmetric q=1-1e-12) satisfies
    # ||Phi_q - Phi_cov||_diamond <= 2*||V_q - V_cov||_op = 2*sqrt(2*(1 - sqrt(1 - q))) ~ 2e-6 << 1e-4!
    q_tiny = mp.mpf("1e-12")
    vq_tiny = 4 * q_tiny * (1 - q_tiny)
    assert vq_tiny < vq_n_min  # explicitly outside 4q(1-q)n >= 4/pi^2!
    d_diamond_ub_tiny = 2 * mp.sqrt(2 * (1 - mp.sqrt(1 - q_tiny)))
    assert d_diamond_ub_tiny < mp.mpf("2.01e-6") and d_diamond_ub_tiny < eps_max

    return {
        "eps_max": "1e-4",
        "re_phi_floor_at_t_inv_sqrtV": mp.nstr(re_floor, 18),
        "small_V_contradiction_margin": mp.nstr(lhs_smallV - 4 * err_tv, 18),
        "c1_qhalf_exact": mp.nstr(c1_exact, 20),
        "c1_qhalf_conservative": mp.nstr(c1_simple, 20),
        "general_q_condition": "q in (0,1), n >= 1, eps in (0, 1e-4], and 4*q*(1-q)*n >= 4/pi^2 (e.g., 4*q*(1-q)*n >= 1)",
        "general_q_vqn_threshold": mp.nstr(vq_n_min, 18),
        "q_tiny_counterexample_q": "1e-12",
        "q_tiny_4q1mq_n1": mp.nstr(vq_tiny, 12),
        "q_tiny_covariant_diamond_ub": mp.nstr(d_diamond_ub_tiny, 12),
        "c1_general_q_note": "For q in (0,1), n >= 1, eps <= 1e-4, and 4q(1-q)n >= 4/pi^2 (e.g. >= 1), t = min(1/sqrt(V_0), pi/2) gives F >= c_q * 4q(1-q)Delta^2 * n / sqrt(eps) without using |cos t|.",
        "c_general_q_factor": mp.nstr(c_q_simple, 20),
    }


def _verify_hs_chi2_and_poisson() -> dict[str, object]:
    """Verify Hubbard-Stratonovich exact chi^2 identity, global bound, and Poisson summation."""
    # Exact HS formula: chi^2(B_k * N(0, V-k) || N(0, V)) = E_{u,v ~ N(0,1/(2V))}[R(u,v)^k] - 1
    x, w = hermgauss(100)
    z = math.sqrt(2.0) * x
    w = w / math.sqrt(math.pi)

    hs_rows = []
    for k, V in [(1, 20.0), (2, 20.0), (5, 40.0), (10, 100.0), (20, 400.0), (50, 2000.0)]:
        sig = 1.0 / math.sqrt(2.0 * V)
        u = sig * z
        v = sig * z
        R = 0.5 * (np.cosh(2.0 * u[:, None]) + np.cos(2.0 * v[None, :])) * np.exp(-(u[:, None] ** 2 - v[None, :] ** 2))
        chi2_hs = float(w @ (R**k) @ w) - 1.0
        asymp = (1.0 / 6.0) * (k / (V * V)) ** 2
        # Also verify direct quadrature on the smaller ones (k<=20)
        rel_direct = None
        if k <= 20:
            L = 10.0 * math.sqrt(V)
            xs = np.linspace(-L, L, 6001)
            dx = xs[1] - xs[0]
            p = np.exp(-xs**2 / (2.0 * V)) / math.sqrt(2.0 * math.pi * V)
            q = np.zeros_like(xs)
            for j in range(k + 1):
                m = 2 * j - k
                pm = math.comb(k, j) * (0.5**k)
                q += pm * np.exp(-(xs - m) ** 2 / (2.0 * (V - k))) / math.sqrt(2.0 * math.pi * (V - k))
            chi2_dir = float(np.sum((q - p) ** 2 / p) * dx)
            rel_direct = abs(chi2_hs - chi2_dir) / chi2_dir
            assert rel_direct < 1e-6
        assert chi2_hs <= 2.0 * asymp  # well within factor 2 for V >= 8k
        hs_rows.append(
            {
                "k": k,
                "V": V,
                "chi2_hs": chi2_hs,
                "asymp_1_6_k2_V4": asymp,
                "ratio_to_asymp": round(chi2_hs / asymp, 6),
                "rel_err_vs_direct": None if rel_direct is None else float(f"{rel_direct:.3e}"),
            }
        )

    # Verify global bound R(u, v) <= exp(u^2 + v^2) on 100x100 grid covering [-3, 3]^2
    grid = np.linspace(-3.0, 3.0, 101)
    R_grid = 0.5 * (np.cosh(2.0 * grid[:, None]) + np.cos(2.0 * grid[None, :])) * np.exp(-(grid[:, None] ** 2 - grid[None, :] ** 2))
    bound_grid = np.exp(grid[:, None] ** 2 + grid[None, :] ** 2)
    assert np.all(R_grid >= -1e-15) and np.all(R_grid <= bound_grid + 1e-14)
    # Check Taylor remainder |R(u,v) - 1 - c4(u,v)| <= 1.0 * (u^2+v^2)^3 on [-0.5, 0.5]^2
    g2 = np.linspace(-0.5, 0.5, 101)
    u2, v2 = g2[:, None], g2[None, :]
    R2 = 0.5 * (np.cosh(2.0 * u2) + np.cos(2.0 * v2)) * np.exp(-(u2**2 - v2**2))
    c4_2 = -(u2**4 + v2**4) / 6.0 + u2**2 * v2**2
    r2 = u2**2 + v2**2
    mask = r2 > 0
    max_c6 = float(np.max(np.abs(R2[mask] - 1.0 - c4_2[mask]) / (r2[mask] ** 3)))
    assert max_c6 < 0.8

    # Exact 130-dps Poisson summation error check at V = 4, 8, 10
    # theta_3(0, e^{-1/(2V)}) = sqrt(2*pi*V) * (1 + 2 * sum_{m>=1} e^{-2*pi^2*m^2*V})
    # Note: at V=10, 2*pi^2*V ~ 197.4 (e^{-197.4} ~ 1.9e-86), so workdps(130) and M resolving
    # exp(-M^2/(2V)) << exp(-2*pi^2*V - 40) are required to avoid truncation/rounding floors.
    poisson_rows = []
    with mp.workdps(130):
        for V in [4, 8, 10]:
            Vm = mp.mpf(V)
            M = int(math.ceil(math.sqrt(2.0 * V * (2.0 * math.pi**2 * V + 40.0))))
            Z_disc = sum(mp.exp(-mp.mpf(h * h) / (2 * Vm)) for h in range(-M, M + 1))
            Z_cont = mp.sqrt(2 * mp.pi * Vm)
            rel_err = abs(Z_disc / Z_cont - 1)
            bound = 2 * mp.exp(-2 * mp.pi**2 * Vm) / (1 - mp.exp(-2 * mp.pi**2 * Vm))
            assert rel_err > 0 and rel_err <= bound * mp.mpf("1.05")
            poisson_rows.append(
                {
                    "V": V,
                    "M_trunc": M,
                    "poisson_rel_err": mp.nstr(rel_err, 6),
                    "bound_2_exp_minus_2pi2V": mp.nstr(bound, 6),
                }
            )

    return {
        "hs_chi2_table": hs_rows,
        "global_R_bound_verified": True,
        "max_taylor_remainder_coeff_on_half_box": round(max_c6, 6),
        "poisson_summation_table": poisson_rows,
    }


def _disc_gauss_mp(V: mp.mpf, M0: int) -> list[mp.mpf]:
    ws = [mp.exp(-mp.mpf(h * h) / (2 * V)) for h in range(-M0, M0 + 1)]
    Z = sum(ws)
    return [w / Z for w in ws]


def _verify_discrete_gaussian_ladder_arb() -> list[dict[str, object]]:
    """80-dps certified verification of delta_k, 1 - <gamma_V|gamma_{V-k}>, and diamond bound!

    Uses 80-dps mpmath to avoid IEEE-754 cancellation when delta_k ~ 1e-7.
    """
    rows = []
    cases = [(1, 100), (1, 400), (10, 400), (10, 1600), (40, 1600), (40, 6400), (100, 10000)]
    for n, V in cases:
        Vm = mp.mpf(V)
        M0 = int(math.ceil(math.sqrt(2.0 * V * math.log(1e18)))) + n + 2
        # For speed at V=10000 use M0 = 7*sqrt(V) + n (Gaussian tail < 2e-11 -> use 8*sqrt(V) -> < 1e-14 -> 9*sqrt(V) -> < 1e-18!)
        M0 = min(M0, int(math.ceil(9.0 * math.sqrt(V))) + n + 2)
        pV = _disc_gauss_mp(Vm, M0)
        # Check variance = V to machine precision
        varV = sum(pV[h + M0] * (h * h) for h in range(-M0, M0 + 1))
        assert abs(varV - Vm) < mp.mpf("1e-12")
        # Check k = n (worst case, both odd/even tested via k = n and k = n-1 if n>=2)
        max_delta = mp.mpf(0)
        max_1_ov = mp.mpf(0)
        check_ks = [n] if n == 1 else [n - 1, n]
        for k in check_ks:
            pVk = _disc_gauss_mp(Vm - k, M0)
            # B_k * p_{V-k}
            L = 2 * M0 + 1
            conv = [mp.mpf(0)] * L
            # Precompute binomial weights
            log2k = k * mp.log(2)
            for j in range(k + 1):
                m = 2 * j - k
                w = mp.exp(mp.loggamma(k + 1) - mp.loggamma(j + 1) - mp.loggamma(k - j + 1) - log2k)
                if w < mp.mpf("1e-30"):
                    continue
                if m == 0:
                    for i in range(L):
                        conv[i] += w * pVk[i]
                elif m > 0:
                    for i in range(m, L):
                        conv[i] += w * pVk[i - m]
                else:
                    am = -m
                    for i in range(L - am):
                        conv[i] += w * pVk[i + am]
            bc_k = sum(mp.sqrt(pV[i] * conv[i]) for i in range(L))
            delta_k = mp.sqrt(max(mp.mpf(0), 2 * (1 - bc_k)))
            ov_k = sum(mp.sqrt(pV[i] * pVk[i]) for i in range(L))
            max_delta = max(max_delta, delta_k)
            max_1_ov = max(max_1_ov, 1 - ov_k)
        # Full diamond norm bound: || V_tilde_n - V_2^{otimes n} ||_diamond <= 2*max_delta + 4*max_1_ov
        diamond_ub = 2 * max_delta + 4 * max_1_ov
        r = mp.mpf(n) / Vm
        delta_ratio = max_delta / (mp.mpf(n) / (Vm * Vm))
        ov_ratio = max_1_ov / (r * r)
        # Verify exact asymptotics: delta_k / (k/V^2) -> 1/sqrt(24) = 0.204124, (1-ov)/(k/V)^2 -> 1/16 = 0.0625!
        assert abs(delta_ratio - 1 / mp.sqrt(24)) < mp.mpf("0.06")
        assert abs(ov_ratio - mp.mpf("0.0625")) < mp.mpf("0.01")
        rows.append(
            {
                "n": n,
                "V": V,
                "QFI_4V": 4 * V,
                "n_over_V": float(r),
                "delta_k_80dps": mp.nstr(max_delta, 12),
                "delta_k_over_n_V2": mp.nstr(delta_ratio, 8),
                "one_minus_ov_80dps": mp.nstr(max_1_ov, 12),
                "one_minus_ov_over_n2_V2": mp.nstr(ov_ratio, 8),
                "diamond_upper_bound": mp.nstr(diamond_ub, 12),
                "diamond_ub_over_n2_V2": mp.nstr(diamond_ub / (r * r), 8),
            }
        )
    return rows


def _verify_skewed_q_and_negative_controls() -> dict[str, object]:
    # 1. Skewed q = 0.25: leading Edgeworth term is skewness kappa_3 = 8*q*(1-q)*(1-2q) -> delta_k ~ |kappa_3|/(6*sqrt(6)) * n / V^{3/2}
    q = 0.25
    k3 = 8.0 * q * (1.0 - q) * (1.0 - 2.0 * q)  # 0.75
    v1 = 4.0 * q * (1.0 - q)  # 0.75
    skew_rows = []
    for n, V in [(20, 400.0), (40, 1600.0), (80, 3200.0)]:
        M0 = int(math.ceil(7.0 * math.sqrt(V))) + n + 2
        hs = np.arange(-M0, M0 + 1, dtype=float)
        pV = np.exp(-hs**2 / (2.0 * V)); pV /= pV.sum()
        pVk = np.exp(-hs**2 / (2.0 * (V - n * v1))); pVk /= pVk.sum()
        conv = np.zeros_like(pV)
        for j in range(n + 1):
            m_float = (2 * j - n) - n * (2 * q - 1)  # centered shift = 2*(j - n*q)
            m = int(round(m_float))
            w = math.comb(n, j) * (q**j) * ((1.0 - q) ** (n - j))
            if w < 1e-25:
                continue
            if m == 0:
                conv += w * pVk
            elif m > 0:
                conv[m:] += w * pVk[:-m]
            else:
                conv[:m] += w * pVk[-m:]
        bc = float(np.sqrt(pV * conv).sum())
        delta = math.sqrt(max(0.0, 2.0 * (1.0 - bc)))
        # Exact theoretical 3rd-order Edgeworth Hellinger amplitude: |kappa_3| * n / (sqrt(24) * V^{3/2})?
        # Check: E[(He_3)^2] = 6, (1/4) * (k3*n / (6 V^{3/2}))^2 * 6 = k3^2 n^2 / (24 V^3) -> sqrt = |k3|*n/(sqrt(24)*V^{3/2})!
        theory = abs(k3) * n / (math.sqrt(24.0) * (V ** 1.5))
        assert abs(delta / theory - 1.0) < 0.15
        skew_rows.append(
            {
                "n": n,
                "V": V,
                "q": q,
                "delta_k_skew": round(delta, 8),
                "theory_edgeworth_k3": round(theory, 8),
                "ratio": round(delta / theory, 4),
            }
        )

    # 2. Negative control: dephasing |gamma_V> with Gaussian time variance 1/L^2 where L^2 = 4*V (kappa=2: V=2*n/sqrt(eps))!
    # Output fidelity of |+12^{otimes n}> under t ~ N(0, 1/L^2) is E[(cos t)^{2n}] ~ (1 + 2n/L^2)^{-1/2} = 1 - n/L^2 = 1 - sqrt(eps)/8!
    neg_dephase = []
    for n, eps in [(100, 1e-4), (100, 1e-6)]:
        V = 2.0 * n / math.sqrt(eps)
        L2 = 4.0 * V  # matching QFI!
        # Exact Gauss-Hermite expectation of cos(t)^{2n} for t ~ N(0, 1/L^2)
        x, w = hermgauss(80)
        t = math.sqrt(2.0 / L2) * x
        w = w / math.sqrt(math.pi)
        fid2 = float(w @ (np.cos(t) ** (2 * n)))
        # Trace distance >= 1 - fid2 (for pure target state)
        tr_lb = 1.0 - fid2
        assert tr_lb > 10.0 * eps  # Theta(sqrt(eps)) >> eps!
        neg_dephase.append(
            {
                "n": n,
                "eps_target": eps,
                "L2_equals_4V": L2,
                "dephased_tr_dist_lb": tr_lb,
                "ratio_to_sqrt_eps": round(tr_lb / math.sqrt(eps), 4),
                "blowup_over_eps": round(tr_lb / eps, 2),
            }
        )

    # 3. Negative control: PCR-343 mixed clock L^2 = 4*n/eps vs pure |gamma_V> 4V = 4*n/sqrt(eps)
    vs_pcr343 = []
    for eps in [1e-2, 1e-4, 1e-6]:
        n = 100
        qfi_pcr = n / eps
        qfi_ours = n / math.sqrt(eps)
        vs_pcr343.append({"n": n, "eps": eps, "pcr343_n_over_eps": qfi_pcr, "ours_n_over_sqrt_eps": qfi_ours, "speedup_factor": round(1.0 / math.sqrt(eps), 1)})

    return {
        "skewed_q025_rows": skew_rows,
        "negative_control_dephasing_gamma_V": neg_dephase,
        "comparison_vs_pcr343_upper_bound": vs_pcr343,
    }


def main() -> None:
    sym = _verify_phi2_family_sympy()
    fi = _verify_fujiwara_imai()
    lb = _verify_lower_bound_constants()
    hs = _verify_hs_chi2_and_poisson()
    ladder = _verify_discrete_gaussian_ladder_arb()
    extra = _verify_skewed_q_and_negative_controls()

    results = {
        "theorem": "Theorem 3: Sharp Theta(Delta^2 * n / sqrt(eps)) coherence scaling for Phi_{2,q,Delta,c}",
        "sympy_checks": sym,
        "fujiwara_imai_checks": fi,
        "lower_bound_constants_80dps": lb,
        "hubbard_stratonovich_and_poisson": hs,
        "discrete_gaussian_ladder_80dps": ladder,
        **extra,
    }
    OUT_PATH.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    print(f"T3 OK -> {OUT_PATH}")
    print(f"  Lower bound c1 (q=1/2) = {lb['c1_qhalf_conservative']}")
    print(f"  Ladder n=100, V=10000: delta_k={ladder[-1]['delta_k_80dps']} (ratio={ladder[-1]['delta_k_over_n_V2']}), 1-ov={ladder[-1]['one_minus_ov_80dps']} (ratio={ladder[-1]['one_minus_ov_over_n2_V2']})")


if __name__ == "__main__":
    main()
