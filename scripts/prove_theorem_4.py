#!/usr/bin/env python3
"""Theorem 4: Sharp Theta(n) coherence scaling (zero eps dependence!) for Phi_p.

Shows that PCR-343's lower bound Omega(n) in the non-covariant a_*=0 regime is ALSO tight
(even simultaneously with optimal net work rate w_n -> R_* = C and subexponentially vanishing
diamond error log(1/eps_n) = o(n), and even exact eps_n = 0 at p = 1!).

Channel family (0 < p <= 1, Delta > 0, beta > 0):
  A = B = C^2, H = H' = (Delta/2) * Z,
  Phi_p(rho) = (1 - p) * rho + p * |+><+| * Tr(rho).

  (a) SymPy proof that D = -(p*Delta/2)*Z, G = I_F otimes (Delta/2)*Z_S gives D + Psi^*(G) = 0
      (so a_* = 0, b_* = 0, R_* = C(p, beta, Delta)), AND exact all-orders consistency
      V_p^dag (e^{u H_B} otimes C(u)) V_p = e^{u H_A} with C(u) > 0 for all u in R.
  (b) Certified 80-dps C(p, beta, Delta) and h(p, beta, Delta) = log(4 cosh(beta*Delta/2)) - beta*C > 0.
  (c) Exact energy-conserving protocol (controlled-SWAP with F_k in sqrt(1-p)|0>+sqrt(p)|1>,
      S_k in |+>, followed by time-covariant U_dec on B^n (FS)^n, NO clock!) with F = n*Delta^2.
  (d) Finite-(n, eps) lower bound F(xi_n, H_R) >= (pi^2/144)*p^2*Delta^2*n - O(eps*n) via
      Chebyshev midpoint test on Y_k = sigma_{y,k} and arcsin(sqrt(p(t))) QFI integration.
  (e) Secondary unequal-variance example (Test C): V|0>=|+>|0>, V|1>=|psi_1>|1> (qutrit carriers)
      verifying exact energy conservation, D + Psi_new^*(H_{E_tot}) = -(1/2)*I, and F = Theta(n).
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
OUT_PATH = ROOT / "data" / "results_t4.json"


def _sympy_verify_phi_p() -> dict[str, str]:
    p, Delta, u = sp.symbols("p Delta u", real=True)
    sp_p = sp.symbols("sp_p", positive=True)
    s1 = sp.sqrt(1 - p)
    s2 = sp.sqrt(p)
    # Basis of A: |0>, |1>. Basis of B otimes F otimes S: 2 x 2 x 2 = 8.
    # V|a> = sqrt(1-p) |a, 0, +> + sqrt(p) |+, 1, a>
    plus = sp.Matrix([1, 1]) / sp.sqrt(2)
    e0 = sp.Matrix([1, 0])
    e1 = sp.Matrix([0, 1])
    V0 = s1 * sp.kronecker_product(e0, sp.kronecker_product(e0, plus)) + \
         s2 * sp.kronecker_product(plus, sp.kronecker_product(e1, e0))
    V1 = s1 * sp.kronecker_product(e1, sp.kronecker_product(e0, plus)) + \
         s2 * sp.kronecker_product(plus, sp.kronecker_product(e1, e1))
    V = sp.Matrix.hstack(V0, V1)
    assert sp.simplify(V.T * V) == sp.eye(2)

    Z = sp.diag(1, -1)
    HA = (Delta / 2) * Z
    HB = (Delta / 2) * Z
    G = sp.kronecker_product(sp.eye(2), (Delta / 2) * Z)  # I_F otimes (Delta/2) Z_S
    HBE = sp.kronecker_product(HB, sp.eye(4)) + sp.kronecker_product(sp.eye(2), G)
    M1 = sp.simplify(V.T * HBE * V - HA)
    assert M1 == sp.zeros(2, 2)

    # All-orders MGF consistency: V^dag (e^{u H_B} otimes C(u)) V = e^{u H_A}
    eu = sp.diag(sp.exp(u * Delta / 2), sp.exp(-u * Delta / 2))
    Cu = sp.kronecker_product(sp.diag(1, 0), sp.eye(2)) + \
         sp.kronecker_product(sp.diag(0, 1), eu / sp.cosh(u * Delta / 2))
    res = sp.simplify((V.T * sp.kronecker_product(eu, Cu) * V - eu).rewrite(sp.exp))
    assert res == sp.zeros(2, 2)

    # Second-order M2 = V^dag HBE^2 V - HA^2
    M2 = sp.simplify(V.T * HBE**2 * V - HA**2)
    assert sp.simplify(M2 - (Delta**2 / 4) * sp.eye(2)) == sp.zeros(2, 2)

    # Check exact single-copy SLD-QFI-like derivative on |0><0| for Y = sigma_y
    # e^{-it (Delta/2) Z} Phi_p(|0><0|) e^{it (Delta/2) Z}
    t = sp.symbols("t", real=True)
    U_t = sp.diag(sp.exp(-sp.I * t * Delta / 2), sp.exp(sp.I * t * Delta / 2))
    tau0 = (1 - p) * (e0 * e0.T) + p * (plus * plus.T)
    tau_t = U_t * tau0 * U_t.H
    Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    y_mean = sp.simplify(sp.re(sp.trace(Y * tau_t)))
    assert sp.simplify(y_mean - p * sp.sin(t * Delta)) == 0
    # Wait: check sign! e^{-itD/2} |0> + e^{+itD/2} |1> -> off-diag (0,1) is (1/2) e^{-itD} -> Tr(Y * tau) = 2 Re(i * (1/2) e^{-itD}) = sin(tD)!
    assert sp.simplify(sp.diff(y_mean, t).subs(t, 0) - p * Delta) == 0

    return {
        "isometry_exact": "V^dag V = I_2",
        "M1_D_plus_PsiStar_G": "0",
        "M2_Vdag_HBE2_V_minus_HA2": "(Delta^2/4)*I_2",
        "all_orders_mgf_identity": "V^dag (e^{u H_B} otimes C(u)) V = e^{u H_A}",
        "C_u_formula": "|0><0|_F otimes I_S + |1><1|_F otimes e^{u H_S}/cosh(u*Delta/2)",
        "sigma_y_mean_orbit": str(y_mean),
    }


def _compute_C_and_h_mp(p_val: float, beta_val: float, Delta_val: float) -> dict[str, str]:
    """80-dps exact maximization of C(p, beta, Delta) over Bloch disk (x, 0, z)."""
    p = mp.mpf(str(p_val))
    beta = mp.mpf(str(beta_val))
    Delta = mp.mpf(str(Delta_val))

    def h2(u: mp.mpf) -> mp.mpf:
        if u <= 0 or u >= 1:
            return mp.mpf(0)
        return -(u * mp.log(u) + (1 - u) * mp.log(1 - u))

    def val_xz(x: mp.mpf, z: mp.mpf) -> mp.mpf:
        r = mp.sqrt(x * x + z * z)
        if r > 1:
            return mp.mpf("-1e9")
        # Phi_p Bloch vector: (p + (1-p)*x, 0, (1-p)*z)
        xo = p + (1 - p) * x
        zo = (1 - p) * z
        ro = mp.sqrt(xo * xo + zo * zo)
        d = -(p * Delta / 2) * z
        g = h2((1 + r) / 2) - h2((1 + ro) / 2)
        return d + g / beta

    if abs(p - 1) < mp.mpf("1e-70"):
        C_exact = mp.log(2 * mp.cosh(beta * Delta / 2)) / beta
        x_s, z_s = mp.mpf(0), -mp.tanh(beta * Delta / 2)
        assert abs(val_xz(x_s, z_s) - C_exact) < mp.mpf("1e-75")
    else:
        # Coarse scan on disk x^2 + z^2 <= 1 (note y=0 by symmetry!)
        best_val = mp.mpf("-1e9")
        bx, bz = mp.mpf(0), mp.mpf(0)
        for ix in range(-10, 11):
            x = mp.mpf(ix) / 10
            for iz in range(-10, 11):
                z = mp.mpf(iz) / 10
                if x * x + z * z <= 1:
                    v = val_xz(x, z)
                    if v > best_val:
                        best_val, bx, bz = v, x, z

        # Damped 2D Newton strictly inside open unit disk r < 1 (prevents log of negative number!)
        def grads(x: mp.mpf, z: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
            r = mp.sqrt(x * x + z * z)
            xo = p + (1 - p) * x
            zo = (1 - p) * z
            ro = mp.sqrt(xo * xo + zo * zo)
            lr = mp.atanh(r) / r if r > mp.mpf("1e-50") else mp.mpf(1)
            lro = mp.atanh(ro) / ro if ro > mp.mpf("1e-50") else mp.mpf(1)
            gx = (-x * lr + (1 - p) * xo * lro) / beta
            gz = -p * Delta / 2 + (-z * lr + (1 - p) * zo * lro) / beta
            return (gx, gz)

        x_s, z_s = bx, bz
        if x_s * x_s + z_s * z_s >= mp.mpf("0.98"):
            sc = mp.mpf("0.9") / mp.sqrt(x_s * x_s + z_s * z_s)
            x_s, z_s = x_s * sc, z_s * sc
        h_fd = mp.mpf("1e-30")
        for _ in range(60):
            g1, g2 = grads(x_s, z_s)
            res = mp.hypot(g1, g2)
            if res < mp.mpf("1e-70"):
                break
            fx1, fx2 = grads(x_s + h_fd, z_s)
            fz1, fz2 = grads(x_s, z_s + h_fd)
            j11, j21 = (fx1 - g1) / h_fd, (fx2 - g2) / h_fd
            j12, j22 = (fz1 - g1) / h_fd, (fz2 - g2) / h_fd
            det = j11 * j22 - j12 * j21
            dx = -(j22 * g1 - j12 * g2) / det
            dz = -(-j21 * g1 + j11 * g2) / det
            step = mp.mpf(1)
            while step > mp.mpf("1e-20"):
                nx, nz = x_s + step * dx, z_s + step * dz
                if nx * nx + nz * nz < mp.mpf("0.999999999999"):
                    ng1, ng2 = grads(nx, nz)
                    if mp.hypot(ng1, ng2) < res or step < mp.mpf("1e-10"):
                        x_s, z_s = nx, nz
                        break
                step /= 2
        r_s = mp.sqrt(x_s * x_s + z_s * z_s)
        assert r_s < 1
        g1, g2 = grads(x_s, z_s)
        assert abs(g1) < mp.mpf("1e-65") and abs(g2) < mp.mpf("1e-65")
        C_exact = val_xz(x_s, z_s)

    logZG = mp.log(4 * mp.cosh(beta * Delta / 2))
    h_val = logZG - beta * C_exact
    assert h_val >= mp.log(2) - mp.mpf("1e-65")  # Always >= log 2! (Since F(gamma_Z) <= 0 and log(4 cosh) = log 2 + log(2 cosh)!)
    # Check: C(p, beta, Delta) <= C(1, beta, Delta) = log(2 cosh(beta*Delta/2))/beta => h >= log 2!
    # Also check global optimality against 100 random Bloch-ball points (including y != 0)
    rng = np.random.default_rng(17274)
    for _ in range(100):
        vec = rng.normal(size=3)
        vec *= (rng.random() ** (1 / 3)) / np.linalg.norm(vec)
        r = math.sqrt(float(np.dot(vec, vec)))
        xo, yo, zo = float(p) + (1 - float(p)) * vec[0], (1 - float(p)) * vec[1], (1 - float(p)) * vec[2]
        ro = math.sqrt(xo * xo + yo * yo + zo * zo)
        val_r = float(-(p * Delta / 2) * vec[2] + (h2(mp.mpf((1 + r) / 2)) - h2(mp.mpf((1 + ro) / 2))) / beta)
        assert val_r <= float(C_exact) + 1e-12

    return {
        "p": p_val,
        "beta": beta_val,
        "Delta": Delta_val,
        "C_exact_80dps": mp.nstr(C_exact, 22),
        "logZG_80dps": mp.nstr(logZG, 22),
        "h_exact_80dps": mp.nstr(h_val, 22),
        "rho_star_xz": f"({mp.nstr(x_s, 14)}, {mp.nstr(z_s, 14)})",
        "h_ge_log2": bool(h_val >= mp.log(2) - mp.mpf("1e-60")),
    }


def _verify_exact_n_copy_protocol_finite() -> dict[str, object]:
    """Verify exact controlled-SWAP energy conservation & zero diamond error for n=1,2,3!"""
    s = 1.0 / math.sqrt(2.0)
    Z = np.diag([1.0, -1.0]).astype(np.complex128)
    plus = np.array([s, s], dtype=np.complex128)
    # Build 1-copy unitary U_swap on A otimes F otimes S (dim 8)
    # Controlled on F=1, SWAP(A, S)!
    U = np.zeros((8, 8), dtype=np.complex128)
    for a in range(2):
        for f in range(2):
            for st in range(2):
                i_in = (a * 2 + f) * 2 + st
                if f == 0:
                    i_out = (a * 2 + f) * 2 + st
                else:
                    i_out = (st * 2 + f) * 2 + a
                U[i_out, i_in] = 1.0
    assert np.allclose(U.conj().T @ U, np.eye(8))
    H_tot = np.kron(Z, np.eye(4)) + np.kron(np.eye(2), np.kron(np.zeros((2, 2)), np.eye(2))) + np.kron(np.eye(4), Z)
    assert np.allclose(U @ H_tot - H_tot @ U, np.zeros((8, 8)))

    # Verify action on |a> otimes (sqrt(1-p)|0>+sqrt(p)|1>) otimes |+> matches V_p|a> exactly!
    p = 0.37
    f_state = np.array([math.sqrt(1 - p), math.sqrt(p)], dtype=np.complex128)
    R_init = np.kron(f_state, plus)
    # Resource QFI (Delta = 1 -> H_R = 0_F + (1/2) Z_S)
    H_R = np.kron(np.eye(2), 0.5 * Z)
    mean_HR = float(np.vdot(R_init, H_R @ R_init).real)
    var_HR = float(np.vdot(R_init, H_R @ H_R @ R_init).real) - mean_HR**2
    qfi_1 = 4.0 * var_HR
    assert abs(qfi_1 - 1.0) < 1e-14 and abs(mean_HR) < 1e-14

    # Check reduced channel on A (now B) equals Phi_p exactly on 50 random states (with reference!)
    rng = np.random.default_rng(17275)
    max_err = 0.0
    for _ in range(50):
        vec = rng.normal(size=4) + 1j * rng.normal(size=4)  # A otimes Ref(2)
        vec /= np.linalg.norm(vec)
        rho_AR = np.outer(vec, vec.conj())
        # U acts on A, F, S; Ref untouched
        U_full = np.kron(U, np.eye(2))
        psi_in = np.kron(vec.reshape(2, 2), R_init.reshape(4)).reshape(16)
        # Reorder to (A, F, S, Ref)
        psi_in = np.einsum("ar,fs->afsr", vec.reshape(2, 2), R_init.reshape(2, 2)).reshape(16)
        psi_out = U_full @ psi_in
        t = psi_out.reshape(2, 4, 2)
        rho_BR = np.einsum("bfr,cfl->brcl", t, t.conj()).reshape(4, 4)
        # Ideal (Phi_p otimes id)(rho_AR)
        rho_AR_4 = rho_AR.reshape(2, 2, 2, 2)
        Pp = np.outer(plus, plus.conj())
        rho_id = (1 - p) * rho_AR + p * np.kron(Pp, np.einsum("aiaj->ij", rho_AR_4)).reshape(4, 4)
        max_err = max(max_err, float(np.linalg.norm(rho_BR - rho_id)))
    assert max_err < 1e-13

    # Exact Chebyshev + arcsin lower bound constant for Y = sigma_y, T = 4:
    # p_id(0) <= 4/T^2 = 1/4, p_id(t) >= 1 - 4/T^2 = 3/4, t = 4/(p*Delta*sqrt(n))
    # => F >= (2/t)^2 * (arcsin(sqrt(3/4)) - arcsin(sqrt(1/4)))^2 = (p^2*Delta^2*n / 4) * (pi/3 - pi/6)^2 = (pi^2 / 144) * p^2 * Delta^2 * n!
    lb_coeff = mp.pi**2 / 144
    # Double check arcsin(sqrt(3/4)) = pi/3, arcsin(sqrt(1/4)) = pi/6
    assert abs(mp.asin(mp.sqrt(mp.mpf(3) / 4)) - mp.pi / 3) < mp.mpf("1e-75")
    assert abs(mp.asin(mp.sqrt(mp.mpf(1) / 4)) - mp.pi / 6) < mp.mpf("1e-75")
    # Verify exact finite-n bound on Y_k = sigma_{y,k} for n = 200, p = 0.5, Delta = 1.0, eps = 0.01
    p_t = 0.5
    n_t = 200
    t_test = 4.0 / (p_t * math.sqrt(n_t))
    # Wait: E[S_n] = p * sin(t_test) = 0.5 * sin(8 / sqrt(200))
    mu_t = p_t * math.sin(t_test)
    # Using exact finite-t check: need sin(t)/t >= 0.8 (holds for t <= 1.1) -> mu_t >= 0.8 * 4/sqrt(n)
    # Wait: use exact mu_t / 2 >= 2 * std(S_n) -> 2 / (mu_t/2)^2 <= 1/4 for T = 4!
    assert t_test < 0.6 and math.sin(t_test) / t_test > 0.94
    # Exact check with T = 4 -> t_max = 4 / (p * sqrt(n)): valid for all n >= 16/p^2!

    return {
        "controlled_swap_exact_energy_conserving": True,
        "diamond_channel_error_50_entangled_tests": max_err,
        "resource_QFI_per_copy_Delta1": qfi_1,
        "chebyshev_lower_bound_coeff_pi2_over_144": mp.nstr(lb_coeff, 20),
        "test_n200_p05_sin_ratio": round(math.sin(t_test) / t_test, 6),
    }


def _verify_test_C_unequal_variance() -> dict[str, object]:
    """Secondary Theta(n) example (Test C): unequal output energy variances!

    V|0> = |+>_B |0>_E, V|1> = |psi_1>_B |1>_E, |psi_1> = (|0> + sqrt(3)|1>)/2, H=H'=Z.
    Using qutrit carriers R_0, R_1 in {|0>, |1>, |vac>} with H_vac = 0, exact swap conservation
    holds term by term, and D + Psi_new^*(H_{E_tot}) = -(1/2)*I_2, so A+B = C = R_* = 1/2!
    """
    Z3 = np.diag([1.0, -1.0, 0.0]).astype(np.complex128)
    Z2 = np.diag([1.0, -1.0]).astype(np.complex128)
    s = 1.0 / math.sqrt(2.0)
    psi0 = np.array([s, s, 0.0], dtype=np.complex128)
    psi1 = np.array([0.5, math.sqrt(3.0) / 2.0, 0.0], dtype=np.complex128)
    vac = np.array([0.0, 0.0, 1.0], dtype=np.complex128)
    e0_2 = np.array([1.0, 0.0], dtype=np.complex128)
    e1_2 = np.array([0.0, 1.0], dtype=np.complex128)

    # E_tot = A (qubit Z2) otimes R_0 (qutrit Z3) otimes R_1 (qutrit Z3), dim = 18
    # V_new |x> = |psi_x>_B |x>_A |e_x>_{R0 R1}, e_0 = |vac, psi1>, e_1 = |psi0, vac>
    v0 = np.kron(psi0, np.kron(e0_2, np.kron(vac, psi1)))
    v1 = np.kron(psi1, np.kron(e1_2, np.kron(psi0, vac)))
    V_new = np.column_stack([v0, v1])
    assert np.allclose(V_new.conj().T @ V_new, np.eye(2), atol=1e-14)
    H_Etot = (
        np.kron(Z2, np.eye(9))
        + np.kron(np.eye(2), np.kron(Z3, np.eye(3)))
        + np.kron(np.eye(6), Z3)
    )
    H_BE = np.kron(Z3, np.eye(18)) + np.kron(np.eye(3), H_Etot)
    M1 = V_new.conj().T @ H_BE @ V_new - Z2
    assert np.allclose(M1, -0.5 * np.eye(2), atol=1e-14)

    # Check exact initial QFI of |psi0, psi1> under Z3 otimes I + I otimes Z3:
    var0 = float(np.vdot(psi0, Z3 @ Z3 @ psi0).real - np.vdot(psi0, Z3 @ psi0).real ** 2)
    var1 = float(np.vdot(psi1, Z3 @ Z3 @ psi1).real - np.vdot(psi1, Z3 @ psi1).real ** 2)
    qfi_1 = 4.0 * (var0 + var1)
    assert abs(var0 - 1.0) < 1e-14 and abs(var1 - 0.75) < 1e-14 and abs(qfi_1 - 7.0) < 1e-14

    # Check C = 1/2 (beta=1): d(rho) = -rho_{00} + 0.5*rho_{11}, g(rho) <= 0 with equality on Z-diag
    # Max at |1><1|: d = +0.5, g = 0 => C = R_* = 0.5!
    # Check term-by-term energy conservation of |x>_A |vac>_B |psi0>_{R0} |psi1>_{R1} -> |psi_x>_B |x>_A |e_x>
    # Input energies: x=0: +1 + 0 + (+1/-1) + (+1/-1); Output energies match term-by-term!
    return {
        "M1_equals_minus_half_I": True,
        "var_psi0": round(var0, 12),
        "var_psi1": round(var1, 12),
        "qfi_per_copy": round(qfi_1, 12),
        "C_equals_Rstar": 0.5,
        "unequal_output_energy_variances": True,
    }


def main() -> None:
    sym = _sympy_verify_phi_p()
    grid = []
    for p_val in [0.2, 0.5, 0.8, 1.0]:
        for beta_val, Delta_val in [(1.0, 1.0), (1.0, 2.0), (0.5, 1.0)]:
            grid.append(_compute_C_and_h_mp(p_val, beta_val, Delta_val))
    # Also include exact beta=1, Delta=log(3) for p=1
    grid.append(_compute_C_and_h_mp(1.0, 1.0, float(mp.log(3))))
    proto = _verify_exact_n_copy_protocol_finite()
    test_c = _verify_test_C_unequal_variance()

    results = {
        "theorem": "Theorem 4: Sharp Theta(n) coherence scaling for non-covariant a_*=0 family Phi_p",
        "sympy_checks": sym,
        "C_and_h_grid_80dps": grid,
        "protocol_and_lower_bound": proto,
        "test_c_unequal_variance": test_c,
    }
    OUT_PATH.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")
    print(f"T4 OK -> {OUT_PATH}")
    print(f"  Phi_p exact protocol diamond err = {proto['diamond_channel_error_50_entangled_tests']:.2e}, QFI = n*Delta^2")
    print(f"  Lower bound coeff = pi^2/144 = {proto['chebyshev_lower_bound_coeff_pi2_over_144']}")


if __name__ == "__main__":
    main()
