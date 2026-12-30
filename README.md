# PC-1727 · Partial Result: Splitting the $a_* = 0$ Coherence Gap ($\Theta(n/\sqrt{\varepsilon})$ vs $\Theta(n)$), Coherence Free-Energy Accounting, and One-Input Rate Attainability

This repository presents a **partial result** toward [Physics Commons PC-1727 (`PC-001727`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1727): *Optimal universal simulation of non-time-covariant quantum channels by thermal operations*.

## Prior Art Explicitly Credited

This work builds directly on (and explicitly credits overlapping foundational facts from):
- **Accepted solution [PCR-343](https://github.com/OpenRSI-Foundation/physics-commons/issues/343)** (Denis Titov, Grade A, 2026-12-08), which disproved universal attainability of the one-input capacity $C$, established the two-input optimal net worst-input rate $R_* = \max_{\Psi\rho=\Psi\sigma}[d(\rho) + \beta^{-1}g(\sigma)] = \min_G(A_G + B_G)$, explicitly noted that $C$ is attainable iff the two-state maximum equals the one-state maximum (Sec. 1; restated as Theorem 1(a)), proved $a_* = 0 \implies R_* = C$ and $a_* = 0 \iff D \in \operatorname{im}(\Psi^*) + \mathbb{R} I_A$ (Sec. 6), and proved $\mathcal{F} = \Theta(n^2/\varepsilon)$ for $a_* > 0$, $\mathcal{F} = 0$ for time-covariant channels, and $\Omega(n) \le \mathcal{F} \le O(n/\varepsilon)$ for non-covariant $a_* = 0$ channels.
- **Upheld [Challenge #2109](https://github.com/OpenRSI-Foundation/physics-commons/issues/2109)**, which rescoped PC-1727 to the coherence cost of reaching $R_*$ and characterizing when $R_* = C$.
- Core literature: Faist–Berta–Brandão (`arXiv:1807.05610`, PRL 122, 200601; `arXiv:1911.05563`, CMP **384**, 1709–1750), Tajima–Takagi (`arXiv:2404.03479`, PRL 134, 170201), Tajima et al. (`arXiv:2507.23760`, `arXiv:2206.11086`), Faist (`arXiv:2601.20155`), Alexander (`arXiv:2612.02405`), Zhang (Nov 2026, one-shot coherence & deterministic work costs), Zhou–Jiang (`arXiv:2003.10559`, PRX Quantum 2, 010343), Tajima–Shiraishi–Saito (`arXiv:1906.04076`, PRR 2, 043374), and Åberg (`arXiv:1304.1060`, PRL 113, 150402).

## Summary of New Results ([`proof.md`](proof.md))

1. **Theorem 1 (`scripts/prove_theorem_1.py`):** Building on PCR-343's primal attainability condition (Sec. 1, restated as Theorem 1(a)) and its $a_* = 0 \implies R_* = C$ result (Sec. 6), proves the dual KKT/superdifferential characterization, the full-rank converse ($R_* = C \implies a_* = 0$ when some $\rho_* \in \mathcal{S}_C$ has $\rho_* > 0$) with its entropy boundary-slope criterion, explicit witnesses for all three realizable $(a_*, R_* - C)$ cells (including a non-unitary qutrit channel in cell $(a_* > 0, R_* = C)$), and 80-dps exact $C$ and gap values for PCR-343's qubit examples.
2. **Theorem 2 (`scripts/prove_theorem_2.py`):** Exact additive decomposition $F_{H_R}(\xi) = F_{H_R}(\mathcal{D}_{H_R}(\xi)) + \beta^{-1} A(\xi, H_R)$, separating QFI $\mathcal{F}$, global asymmetry $A$ ($\Theta(\log n)$ for $|+^{\otimes n}\rangle$, $\frac{1}{2}\log(n/\sqrt{\varepsilon}) + O(1)$ for $|\gamma_V\rangle$), local coherence $n\log 2$, and ground-shifted up-front free energy $\beta^{-1} D(|\gamma_V\rangle \| \gamma_{H_R})$, plus exact second-law violation checks and a sparse huge-gap negative control.
3. **Theorem 3 (`scripts/prove_theorem_3.py`):** Resolves the **exact** $\Theta(\Delta^2 n / \sqrt{\varepsilon})$ QFI scaling (improving PCR-343's $O(n/\varepsilon)$ bound by $1/\sqrt{\varepsilon}$ and $\Omega(n)$ by $1/\sqrt{\varepsilon}$!) for the non-covariant $a_* = 0, b_* > 0$ qutrit family $\Phi_{2,q,\Delta,c}$ (exact matching upper bound at $q = 1/2$ for all $n \ge 1$ and $\log(1/\varepsilon_n) = o(n)$ via a pure discrete-Gaussian variance-matching ladder $|\gamma_V\rangle$ and exact Hubbard–Stratonovich $\chi^2$ identity; lower bound via Fujiwara–Imai + Uhlmann + characteristic function for $q = 1/2$ at all $n \ge 1, \varepsilon \in (0, 10^{-4}]$, and for general $q \in (0, 1)$ whenever $\varepsilon \in (0, 10^{-4}]$ and $4q(1-q)n \ge 4/\pi^2$, e.g., $\ge 1$, explicitly noting the covariant approximation at $q = 10^{-12}, n = 1, \varepsilon = 10^{-4}$).
4. **Theorem 4 (`scripts/prove_theorem_4.py`):** Resolves the **exact** $\Theta(n\Delta^2)$ QFI scaling (zero $\varepsilon$-dependence; even exact $\varepsilon = 0$ at $p = 1$) for the non-covariant $a_* = 0$, all-orders-consistent qubit family $\Phi_p(\rho) = (1-p)\rho + p|+\rangle\langle+|\operatorname{Tr}(\rho)$ simultaneously with $w_n \to R_* = C(p, \beta, \Delta)$, plus unequal-variance qutrit witness Test C.
5. **Theorem 5 (`scripts/prove_theorem_5.py`):** Complete 4-way taxonomy proving **no single universal function of $(n, \varepsilon)$** governs the $a_* = 0$ non-covariant regime ($\alpha = 0$ and $\alpha = 1/2$ both occur!), plus exact closed-form analysis of $X$-amplitude damping ($C(u) \succ 0$ for all $u \in \mathbb{R}$) and moment-truncation controls.
6. **Dynamic primary-source audit (`scripts/audit_literature.py`):** `12` calculation-checked entries (`1` flagged: `AUD-10`, PC-1727 listing prints CMP volume `386` instead of Crossref `384`) and `13` manual reading entries.

## Figures

- `figures/fig1_coherence_scaling.png` — Coherence scaling regimes ($n = 100$) and certified 80-dps $|\gamma_V\rangle$ errors.
- `figures/fig2_rate_and_asymmetry.png` — $C$ vs $R_*$ across Theorem 1 benchmarks and global asymmetry vs local coherence.

## Reproduction

```bash
bash verify.sh
```

Requires Python 3.12+/3.13+ with `sympy`, `mpmath`, `python-flint`, `numpy`, `matplotlib`, and `g++` with C++17 support. `verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O` with exit code `2`, runs Theorems 1–5, the dynamic audit, deterministic figure generation, a zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check, hygiene/math checks, `manifest.json` SHA-256 verification, and `36/36` adversarial tamper tests.

## Licensing & Hygiene

- Zero redistributed PDFs, `.tex` files, or private data.
- Text and data: CC BY 4.0. Code: Apache-2.0 (`LICENSE`).
- Author: Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6`.
