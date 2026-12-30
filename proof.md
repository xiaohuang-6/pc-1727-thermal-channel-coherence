# Sub-Regime Resolution of Coherence Scaling, Coherence Free-Energy Accounting, and One-Input Rate Attainability for PC-1727

**Problem:** [PC-1727 (`PC-001727`) — Optimal universal simulation of non-time-covariant quantum channels by thermal operations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1727)  
**Scope:** **Partial result** building explicitly on accepted community solution [PCR-343 (Denis Titov, Grade A, #343)](https://github.com/OpenRSI-Foundation/physics-commons/issues/343) and upheld [Challenge #2109](https://github.com/OpenRSI-Foundation/physics-commons/issues/2109).

---

## 0. Preliminaries and Notation (Following PCR-343)

Let $\Phi: A \to B$ be a finite-dimensional quantum channel (CPTP map) between systems with Hermitian Hamiltonians $H$ on $A$ and $H'$ on $B$, in contact with a heat bath $L$ at inverse temperature $\beta > 0$ ($\gamma_L = e^{-\beta H_L}/Z_L$). All logarithms are natural. Let $V: A \to B \otimes E$ be a minimal Stinespring isometry with complementary channel $\Psi(\rho) = \operatorname{Tr}_B[V\rho V^\dagger]$. Define
$$
F_H(\rho) = \operatorname{Tr}(H\rho) - \beta^{-1} S(\rho), \qquad
D = \Phi^*(H') - H, \qquad d(\rho) = \operatorname{Tr}(D\rho), \qquad
g(\sigma) = S(\sigma) - S(\Phi\sigma).
$$
The one-input thermodynamic capacity is
$$
C = \max_{\rho} \bigl[d(\rho) + \beta^{-1} g(\rho)\bigr], \qquad
\mathcal{S}_C = \operatorname{argmax}_{\rho} \bigl[d(\rho) + \beta^{-1} g(\rho)\bigr].
$$
In the joint net free-energy convention of PCR-343, every independent clock, battery, catalyst, and nonthermal ancilla belongs to $R$ with initial state $\xi_R$ and final unconditional marginal $\xi'_{\rho_n}$ (no credit for correlations with $L'$ or $B^n$), global energy is conserved ($[U, H_{\mathrm{tot}}] = 0$), and the worst-input net work debit per use is
$$
W_n(\rho_n) = F_{H_R}(\xi_R) - F_{H_R}(\xi'_{\rho_n}), \qquad
w_n = \sup_{\rho_n} \frac{W_n(\rho_n)}{n}.
$$
PCR-343 established that over all such simulations with full diamond-norm error $\varepsilon_n = \|\widetilde\Phi_n - \Phi^{\otimes n}\|_\diamond \to 0$,
$$
R_* = \inf \limsup_{n\to\infty} w_n
= \max_{\substack{\rho,\sigma \\ \Psi\rho = \Psi\sigma}} \bigl[d(\rho) + \beta^{-1} g(\sigma)\bigr]
= \min_{G = G^\dagger \text{ on } E} \bigl(A_G + B_G\bigr),
$$
where $A_G = \max_\rho [d(\rho) + \operatorname{Tr}(G\Psi\rho)]$ and $B_G = \max_\sigma [\beta^{-1} g(\sigma) - \operatorname{Tr}(G\Psi\sigma)]$, and showed using the time-translation SLD quantum Fisher information $\mathcal{F}(\xi_n, H_R)$ (normalized to $4\operatorname{Var}(H_R)$ on pure states) that for subexponentially vanishing $\varepsilon_n$ ($\log(1/\varepsilon_n) = o(n)$) with
$$
a_* = \max_{\Psi\rho = \Psi\sigma} |d(\rho) - d(\sigma)|,
$$
one has $\mathcal{F} = \Theta(n^2/\varepsilon_n)$ if $a_* > 0$, $\mathcal{F} = 0$ if $\Phi$ is time-covariant, and $\Omega(n) \le \mathcal{F} \le O(n/\varepsilon_n)$ if $a_* = 0$ and $\Phi$ is non-time-covariant. Notice that $a_* = 0$ holds if and only if $D \in \operatorname{im}(\Psi^*) + \mathbb{R} I_A$, i.e., there exist Hermitian $G$ on $E$ and $c \in \mathbb{R}$ with $D + \Psi^*(G) = c I_A$.

**What remains open after PCR-343 and #2109:**
1. Sharp $(n, \varepsilon)$ growth of $\mathcal{F}(\xi_n, H_R)$ inside the $\Omega(n)$-to-$O(n/\varepsilon)$ gap ($a_* = 0$, non-covariant).
2. Explicit accounting of the free-energy contribution of the coherence source in the work balance.
3. Characterization of the channels for which the one-input rate $C$ is attainable ($R_* = C$).

**What this work builds on vs. what is new (explicit attribution to PCR-343):** We directly adopt PCR-343's two-input formula $R_*$, its coherent position decoder $U_{\mathrm{dec}}$, and the facts already proved in PCR-343 that $R_* = C$ holds iff the two-state maximum equals the one-state maximum (PCR-343 Sec. 1; restated as Theorem 1(a) below) and that $a_* = 0 \implies R_* = C$ with $a_* = 0 \iff D \in \operatorname{im}(\Psi^*) + \mathbb{R} I_A$ (PCR-343 Sec. 6). Building on those foundations, our new contributions are: (i) the dual KKT/superdifferential criterion, the full-rank converse ($R_* = C \implies a_* = 0$ when some $\rho_* \in \mathcal{S}_C$ has $\rho_* > 0$) with its entropy boundary-slope criterion, witnesses for all three realizable $(a_*, R_* - C)$ cells (including a non-unitary qutrit cell with $a_* > 0, R_* = C$ and $\dim\ker\Psi = 1$ witness $V_{k1}$), and 80-dps sharpening of PCR-343 Qubit 2 (Theorem 1(b)–(d)); (ii) exact global-asymmetry/free-energy accounting of the coherence source (Theorem 2); and (iii) splitting the open $a_* = 0$ interval into provably distinct exact exponents $\alpha = 1/2$ ($\Theta(\Delta^2 n / \sqrt{\varepsilon})$) and $\alpha = 0$ ($\Theta(n)$, even at $\varepsilon = 0$ for the replacer endpoint), proving that no single function of $(n, \varepsilon)$ governs the $a_* = 0$ non-covariant regime (Theorems 3–5). Extending exact exponents to arbitrary remaining $a_* = 0$ non-covariant channels (including general non-injective $\Psi$, nontrivial $G$, and possible $k \ge 3$ sub-regimes) remains **open**.

---

## 1. Theorem 1 — Complete Characterization of One-Input Rate Attainability ($R_* = C$)

**Theorem 1.** Let $\Phi: A \to B$ be any finite-dimensional channel with $H, H'$, $\beta > 0$, minimal Stinespring isometry $V: A \to B \otimes E$, and complement $\Psi: A \to E$. Then:

**(a) Primal fiber equivalence (already noted in PCR-343 Sec. 1).** $R_* = C$ if and only if for all density operators $\rho, \sigma$ on $A$ with $\Psi(\rho) = \Psi(\sigma)$, $d(\rho) + \beta^{-1} g(\sigma) \le C$ (i.e., the two-state maximum equals the one-state maximum $C$).

**(b) Dual KKT / superdifferential characterization.** $R_* = C$ if and only if there exist $\rho_* \in \mathcal{S}_C$, a Hermitian operator $G$ on $E$, and $\lambda \in \mathbb{R}$ such that
$$
D + \Psi^*(G) \le \lambda I_A, \qquad \operatorname{supp}(\rho_*) \subseteq \ker\!\bigl(\lambda I_A - D - \Psi^*(G)\bigr),
$$
and
$$
\rho_* \in \operatorname{argmax}_{\sigma} \bigl[\beta^{-1} g(\sigma) - \operatorname{Tr}(G\Psi\sigma)\bigr].
$$
Equivalently, $\beta\Psi^*(G)$ lies in the concave superdifferential $\partial^+ g(\rho_*)$ (which at full rank $\rho_* > 0$ and $\Phi(\rho_*) > 0$ reduces to the single operator $\Phi^*(\log\Phi(\rho_*)) - \log\rho_*$).

*Proof.* ($\Rightarrow$) Suppose $R_* = C$, pick any $\rho_* \in \mathcal{S}_C$, and let $G$ be a minimizer of $A_G + B_G = R_* = C$ (guaranteed by PCR-343 Eq. (4)). Then
$$
C = d(\rho_*) + \beta^{-1} g(\rho_*) = \bigl[d(\rho_*) + \operatorname{Tr}(G\Psi\rho_*)\bigr] + \bigl[\beta^{-1} g(\rho_*) - \operatorname{Tr}(G\Psi\rho_*)\bigr] \le A_G + B_G = C.
$$
Hence both inequalities are equalities: $\rho_*$ maximizes $\operatorname{Tr}[\rho(D + \Psi^*(G))]$ over states (so $D + \Psi^*(G) \le \lambda I_A$ with $\lambda = A_G$ and $\operatorname{supp}(\rho_*) \subseteq \ker(\lambda I_A - D - \Psi^*(G))$), and $\rho_*$ maximizes $\beta^{-1} g(\sigma) - \operatorname{Tr}(G\Psi\sigma)$. ($\Leftarrow$) Conversely, given such $(\rho_*, G, \lambda)$, we have $A_G = \lambda = d(\rho_*) + \operatorname{Tr}(G\Psi\rho_*)$ and $B_G = \beta^{-1} g(\rho_*) - \operatorname{Tr}(G\Psi\rho_*)$, so $C \le R_* \le A_G + B_G = d(\rho_*) + \beta^{-1} g(\rho_*) = C$. $\square$

**(c) Full-rank collapse theorem.** Suppose some $\rho_* \in \mathcal{S}_C$ has full rank ($\rho_* > 0$). Combining the new converse ($R_* = C \implies a_* = 0$ at full rank) with the implication $a_* = 0 \implies R_* = C$ and Kraus-span characterization $a_* = 0 \iff D \in \operatorname{im}(\Psi^*) + \mathbb{R} I_A$ already proved in PCR-343 Sec. 6 yields
$$
R_* = C \iff a_* = 0 \iff D \in \operatorname{im}(\Psi^*) + \mathbb{R} I_A \iff \exists G = G^\dagger,\ c \in \mathbb{R}:\ V^\dagger(H' \otimes I_E + I_B \otimes G)V = H + c I_A.
$$
Moreover, a sufficient checkable condition forcing every $\rho_* \in \mathcal{S}_C$ to have full rank is: letting $P_\perp = I_A - \operatorname{supp}(\rho_*)$ and $Q_\perp = I_B - \operatorname{supp}(\Phi\rho_*)$, there exists a full-rank state $\rho_0 > 0$ such that $\operatorname{Tr}(P_\perp \rho_0) > \operatorname{Tr}(Q_\perp \Phi\rho_0)$ — in particular, this holds automatically whenever $\operatorname{supp}(\Phi\rho_*) = B$ (e.g., for every strictly positive channel).

*Proof.* If $\rho_* > 0$ and $R_* = C$, part (b) gives $D + \Psi^*(G) \le \lambda I_A$ with $\mathbb{C}^{d_A} = \operatorname{supp}(\rho_*) \subseteq \ker(\lambda I_A - D - \Psi^*(G))$, so $D + \Psi^*(G) = \lambda I_A$, i.e., $a_* = 0$. The converse ($a_* = 0 \implies R_* = C$) follows immediately as in PCR-343 Sec. 6 since $d(\rho) = d(\sigma)$ whenever $\Psi\rho = \Psi\sigma$.

For the full-rank criterion, suppose $P_\perp \ne 0$ and set $\rho_t = (1-t)\rho_* + t\rho_0$ for $t \in (0, 1)$. Pinching $\rho_t$ onto $P \oplus P_\perp$ (with $P = \operatorname{supp}(\rho_*)$) cannot decrease entropy, so
$$
S(\rho_t) - S(\rho_*) \ge t \operatorname{Tr}(P_\perp \rho_0) \log(1/t) - O(t).
$$
When $Q_\perp = 0$, $S(\Phi\rho_t) - S(\Phi\rho_*) = O(t)$ by smoothness of $-x\log x$ on $(0, 1]$; more generally, decomposing $\Phi\rho_t$ along $Q \oplus Q_\perp$ and bounding the eigenvalues in $Q_\perp$ by Weyl's inequality gives $S(\Phi\rho_t) - S(\Phi\rho_*) = t\operatorname{Tr}(Q_\perp\Phi\rho_0)\log(1/t) + O(t)$. Since $d(\rho_t) - d(\rho_*) = O(t)$, we obtain
$$
\bigl[d(\rho_t) + \beta^{-1} g(\rho_t)\bigr] - \bigl[d(\rho_*) + \beta^{-1} g(\rho_*)\bigr]
= \frac{t}{\beta}\bigl[\operatorname{Tr}(P_\perp \rho_0) - \operatorname{Tr}(Q_\perp \Phi\rho_0)\bigr]\log(1/t) + O(t) > 0
$$
for sufficiently small $t > 0$, contradicting $\rho_* \in \mathcal{S}_C$. $\square$

*Immediate corollary (2-line proof of strict gaps in PCR-343).* For the $X$-measure $Z$-record channel ($H = \Delta|1\rangle\langle 1|$, either $H' = cI$ or $H' = H$), $\Phi(\rho)$ has full rank whenever $\rho \ne |\pm\rangle\langle\pm|$ (at $\rho = |\pm\rangle\langle\pm|$, $\operatorname{Tr}(P_\perp \rho_0) = \operatorname{Tr}(Q_\perp\Phi\rho_0) = 1/2$ for $\rho_0 = I/2$, so one checks directly that $\rho_* \ne |\pm\rangle\langle\pm|$: for Qubit 1, $\rho_* = \gamma_H > 0$; for Qubit 2 at $\beta\Delta = \log 3$, the unique 1D-reduced KKT solution in `scripts/prove_theorem_1.py` has $\lambda_{\min}(\rho_*) = 0.00444077\ldots > 0$). Once $\rho_* > 0$, part (c) gives $R_* > C$ immediately because $\operatorname{im}(\Psi^*) = \operatorname{span}\{I, X\}$ whereas $\operatorname{Tr}(DZ) = \Delta \ne 0$, bypassing the Bloch-ball quadratic bound.

**(d) Realizable cells of $(a_*, R_* - C)$.** The cell $(a_* = 0, R_* > C)$ is impossible. All three remaining cells are realizable:
- **Cell $(a_* = 0, R_* = C)$:** Every time-covariant channel; every channel with injective complement ($\ker\Psi = \{0\}$), e.g., $X$-amplitude damping; $\Phi_{2,q,\Delta,c}$ (Theorem 3); and $\Phi_p$ (Theorem 4).
- **Cell $(a_* > 0, R_* = C)$:** Every non-covariant unitary ($g \equiv 0$, $R_* = C = \lambda_{\max}(D)$); every **noisy isometry** $\Phi(\rho) = W(\rho \otimes \sigma_0)W^\dagger$ (equivalently constant $\Psi(\rho) = \operatorname{Tr}(\rho)\sigma_0$, so $g(\rho) \equiv -S(\sigma_0)$ is constant and $R_* = C = \lambda_{\max}(D) - \beta^{-1} S(\sigma_0)$); and even **non-unitary, non-isometric** channels with nontrivial $g$, e.g., $A = \mathbb{C}^3, B = \mathbb{C}^4$, $H = \operatorname{diag}(0, 1, 10)$, $H' = \operatorname{diag}(0, 1, 10, 10)$, $K_0 = |1\rangle\langle 0| + |0\rangle\langle 1|$, $K_1 = |2\rangle\langle 2|/\sqrt{2}$, $K_2 = |3\rangle\langle 2|/\sqrt{2}$. Here $D = \operatorname{diag}(1, -1, 0)$, $\Psi(|0\rangle\langle 0|) = \Psi(|1\rangle\langle 1|) = |0\rangle\langle 0|$ so $a_* \ge 2 > 0$, while $g(\sigma) = -D(\sigma \| \Pi(\sigma)) - \sigma_{22}\log 2 \le -\sigma_{22}\log 2 \le 0$ (where $\Pi$ pinches onto $\operatorname{span}\{|0\rangle,|1\rangle\}\oplus\operatorname{span}\{|2\rangle\}$), giving $C = R_* = 1$ with dual witness $G = 0$ and $\rho_* = |0\rangle\langle 0|$.
- **Cell $(a_* > 0, R_* > C)$:** PCR-343 Qubit 1 ($C = 0, R_* = \log(3/2)$), Qubit 2 ($C = 0.5952250\ldots, R_* = \log(3)/\sqrt{2} = 0.7768362\ldots$, exact gap $0.1816112\ldots$ at $\beta = 1, \Delta = \log 3$), and the true $\dim\ker\Psi = 1$ qubit-to-qutrit channel $V_{k1}$ ($V|0\rangle = (\sqrt{3}|00\rangle+|11\rangle)/2$, $V|1\rangle = (|01\rangle + \sqrt{3}|20\rangle)/2$, $H = Z, H' = 0$, $\ker\Psi = \operatorname{span}\{Z\}$, $a_* = 2$, $C \approx 0.4552$, $R_* \ge 0.7241 > C$).

All benchmarks and negative controls (perturbing $G$ strictly raises $A_G + B_G$) are verified in `scripts/prove_theorem_1.py` (`data/results_t1.json`).

---

## 2. Theorem 2 — Exact Free-Energy Accounting of the Coherence Source

**Theorem 2.** Let $(R, H_R, \xi)$ be any finite-dimensional coherence source at inverse temperature $\beta > 0$, and let $\mathcal{D}_{H_R}(\xi) = \sum_e \Pi_e \xi \Pi_e$ be the global energy-basis pinching channel. Define the relative entropy of asymmetry
$$
A(\xi, H_R) := D\!\bigl(\xi \,\|\, \mathcal{D}_{H_R}(\xi)\bigr) = S\!\bigl(\mathcal{D}_{H_R}(\xi)\bigr) - S(\xi) \ge 0.
$$
Then:

**(a) Exact additive decomposition.** Since $\operatorname{Tr}(H_R \xi) = \operatorname{Tr}(H_R \mathcal{D}_{H_R}(\xi))$,
$$
F_{H_R}(\xi) = F_{H_R}\!\bigl(\mathcal{D}_{H_R}(\xi)\bigr) + \beta^{-1} A(\xi, H_R),
$$
and the net work debit splits cleanly into an energy-diagonal part and a net coherence-free-energy part:
$$
W_n(\rho_n) = \bigl[F_{H_R}(\mathcal{D}_{H_R}(\xi)) - F_{H_R}(\mathcal{D}_{H_R}(\xi'_{\rho_n}))\bigr] + \beta^{-1}\bigl[A(\xi, H_R) - A(\xi'_{\rho_n}, H_R)\bigr].
$$
Because $A(\xi, H_R)$ appears in both the initial investment and the returned credit, an implementation that returns $\xi'_{\rho_n}$ with $A(\xi_n, H_R) = o(n)$ still achieves $R_*$ even if zero credit is granted for returned coherence $A(\xi'_{\rho_n}, H_R)$.

**(b) Global asymmetry vs. local coherence vs. QFI vs. up-front free energy.**
1. For $|+\rangle^{\otimes n}$ under $H_R^{(n)} = (\Delta/2) Z^{(n)}$ (Theorem 4): $\mathcal{F} = n\Delta^2 = \Theta(n)$, whereas the **global** asymmetry is only
   $$
   A\bigl(|+^{\otimes n}\rangle, H_R^{(n)}\bigr) = H\bigl(\mathrm{Bin}(n, 1/2)\bigr) = \frac{1}{2}\log\!\left(\frac{\pi e n}{2}\right) - \frac{1}{4n} + O(n^{-2}) = \Theta(\log n),
   $$
   strictly smaller than the sum of **local** single-site coherences $n\log 2 = \Theta(n)$.
2. For the pure discrete-Gaussian clock $|\gamma_V\rangle$ of Theorem 3 ($H_R = \Delta \operatorname{diag}(-M_0, \ldots, M_0)$, $V = \kappa n / \sqrt{\varepsilon}$, $M_0 = \lceil\sqrt{2V\log(100n/\varepsilon)}\rceil + n$): $\mathcal{F} = 4\Delta^2 V + O(e^{-2\pi^2 V}) = \Theta(\Delta^2 n / \sqrt{\varepsilon})$, whereas
   $$
   A(|\gamma_V\rangle, H_R) = S(p_V) = \frac{1}{2}\log(2\pi e V) + O(V^{-1}) = \frac{1}{2}\log\!\left(\frac{n}{\sqrt{\varepsilon}}\right) + O(1) = o(n)
   $$
   for every $\log(1/\varepsilon) = o(n)$. Note that $A(|\gamma_V\rangle)$ exceeds $A(|+_{12}^{\otimes n}\rangle, H_B^{(n)}) = H(\mathrm{Bin}(n, 1/2))$ by $\frac{1}{4}\log(1/\varepsilon) + O(1) > 0$.
3. Shifting the ground energy of $H_R$ to $0$, the **up-front** non-equilibrium free energy relative to $\gamma_{H_R}$ is
   $$
   \beta^{-1} D(|\gamma_V\rangle \,\|\, \gamma_{H_R}) = \Delta M_0 + \beta^{-1}\log Z_{H_R} = \Theta\!\left(\Delta \sqrt{n \log(n/\varepsilon)}\,\varepsilon^{-1/4}\right),
   $$
   which becomes **superlinear** in $n$ when $\varepsilon = o(n^{-2})$, yet is refunded up to $O(\log(n/\varepsilon)) = o(n)$ upon return.
4. For any discrete unit-gap ladder distribution $p$ of variance $V$, the discrete entropy-power bound gives $A(|\psi\rangle, H_R) = S(p) \le \frac{1}{2}\log(2\pi e (V + 1/12))$.

**(c) Second-law violation if coherence free energy is omitted.** For $\Phi_{p=1}(\rho) = |+\rangle\langle +|\operatorname{Tr}(\rho)$ with $H = H' = (\Delta/2)Z$, $C = R_* = \beta^{-1}\log(2\cosh(\beta\Delta/2)) = [F_H(I/2) - F_H(\gamma_H)] + \beta^{-1}\log 2$. Dropping the local coherence term $\beta^{-1}\log 2$ undercounts the debit by $\beta^{-1}\log 2$ per copy (and dropping the global term $A(|+^{\otimes n}\rangle, H^{(n)})$ undercounts the total debit by $H(\mathrm{Bin}(n, 1/2))/\beta$ nats).

**(d) No universal $A \ge c\log\mathcal{F}$ lower bound without faithfulness.** For the sparse huge-gap qubit mixture $\xi = (1-p)|0\rangle\langle 0| + p|+_{0,M}\rangle\langle +_{0,M}|$ with $H = \operatorname{diag}(0, M)$ and $M = \sqrt{\mathcal{F}_0}/p$, exact diagonalization yields $\mathcal{F}_{\mathrm{SLD}}(\xi, H) = p^2 M^2 = \mathcal{F}_0$ fixed while $A(\xi, H) \le p\log 2 \to 0$ as $p \to 0$.

Verified to 80 dps in `scripts/prove_theorem_2.py` (`data/results_t2.json`).

---

## 3. Theorem 3 — Sharp $\Theta(\Delta^2 n / \sqrt{\varepsilon})$ Scaling for $\Phi_{2,q,\Delta,c}$

Define the explicit finite-dimensional channel family $\Phi_{2,q,\Delta,c}$ for $q \in (0, 1)$, $\Delta > 0$, $c \in \mathbb{R}$:
$$
A = B = \mathbb{C}^3, \quad E = \mathbb{C}^2, \quad
H = \operatorname{diag}\bigl(0,\, (2q-1)\Delta,\, (1-2q)\Delta\bigr), \quad
H' = \operatorname{diag}\bigl(c,\, c+\Delta,\, c-\Delta\bigr),
$$
with Kraus operators ($|\psi_q\rangle = \sqrt{q}|1\rangle + \sqrt{1-q}|2\rangle$, $|\psi_q^\perp\rangle = \sqrt{1-q}|1\rangle - \sqrt{q}|2\rangle$)
$$
K_0 = |0\rangle\langle 0| + |\psi_q\rangle\langle 1|, \qquad K_1 = |\psi_q^\perp\rangle\langle 2|.
$$
Direct calculation verifies $K_0^\dagger K_0 + K_1^\dagger K_1 = I_3$, $D = \Phi^*(H') - H = c I_3$ (hence $a_* = 0$, $R_* = C = c$, achieved with $G = -c I_2$), and $\Phi_{2,q,\Delta,c}$ is not time-covariant because $e^{-itH'}|\psi_q\rangle\langle\psi_q|e^{itH'} \ne |\psi_q\rangle\langle\psi_q|$. Define the second-order energy-variance discrepancy operator
$$
M_2(G) := V^\dagger(H'\otimes I_E + I_B\otimes G)^2 V - H^2 = \operatorname{diag}\bigl(0,\, 4q(1-q)\Delta^2,\, 4q(1-q)\Delta^2\bigr).
$$
Since $\Psi(|0\rangle\langle 0|) = \Psi(|1\rangle\langle 1|) = |0\rangle\langle 0|$, the second-order discrepancy is strictly positive:
$$
b_* := \inf_{G:\, D + \Psi^*(G) = c I_A} \max_{\Psi\rho = \Psi\sigma} \bigl|\operatorname{Tr}[M_2(G)(\rho - \sigma)]\bigr| = 4q(1-q)\Delta^2 > 0.
$$
(For $q = 1/2$, $H = 0$ and $b_* = \Delta^2$.)

**Theorem 3.**
**(a) Lower bound (for $q = 1/2$: all $n \ge 1, \varepsilon \in (0, 10^{-4}]$; for general $q \in (0, 1)$: all $(q, n, \varepsilon)$ with $\varepsilon \in (0, 10^{-4}]$ and $4q(1-q)n \ge 4/\pi^2$, e.g. $4q(1-q)n \ge 1$).** For *every* finite-dimensional thermal-operation simulator (arbitrary Gibbs bath $L$, arbitrary mixed resource $\xi_n$ on $R$ with arbitrary $H_R$, arbitrary energy-conserving unitary $U$, and *regardless* of the net work debit $W_n$) achieving full diamond-norm error $\|\widetilde\Phi_n - \Phi_{2,q,\Delta,c}^{\otimes n}\|_\diamond \le \varepsilon$:
- At $q = 1/2$, for **all** $n \ge 1$ and $\varepsilon \in (0, 10^{-4}]$:
  $$\mathcal{F}(\xi_n, H_R) \ge c_{1/2}\,\Delta^2\,\frac{n}{\sqrt{\varepsilon}}, \qquad c_{1/2} = \frac{0.47(1 - e^{-1/2})}{\sqrt{2}} = 0.1307657\ldots$$
- For **general** $q \in (0, 1)$, for all $n \ge 1$ and $\varepsilon \in (0, 10^{-4}]$ satisfying $4q(1-q)n \ge 4/\pi^2 \approx 0.4053$ (in particular, whenever $4q(1-q)n \ge 1$):
  $$\mathcal{F}(\xi_n, H_R) \ge c_q\,4q(1-q)\Delta^2\,\frac{n}{\sqrt{\varepsilon}}, \qquad c_q = \frac{0.47(1 - e^{-2/\pi^2})}{\sqrt{2}} = 0.0609611\ldots$$

*(Sharpness of the $4q(1-q)n \ge 4/\pi^2$ restriction.)* Some lower threshold on $4q(1-q)n$ is strictly necessary: at $q = 10^{-12}, n = 1, \varepsilon = 10^{-4}$ (where $4q(1-q)n \approx 4\times 10^{-12} \ll 4/\pi^2$), the time-covariant channel with $K_0 = |0\rangle\langle 0| + |2\rangle\langle 1|$, $K_1 = |1\rangle\langle 2|$ satisfies $\|\Phi_{2,q} - \Phi_{2,0}\|_\diamond \le 2\|V_q - V_0\|_{\mathrm{op}} = 2\sqrt{2(1 - \sqrt{1-q})} \approx 2.00\times 10^{-6} < \varepsilon$ and requires $\mathcal{F} = 0$ (and symmetrically near $q = 1$ with $K_0 = |0\rangle\langle 0| + |1\rangle\langle 1|, K_1 = -|2\rangle\langle 2|$). We thank the reviewer for catching the omission of this hypothesis in the initial version.

*Proof.* By the Fujiwara–Imai purification characterization of SLD QFI (verified for full-rank and rank-deficient states in `scripts/prove_theorem_3.py`), purify $\xi_n = \sum_{i: p_i > 0} p_i |i\rangle\langle i|$ to $|\Omega\rangle = \sum_{i: p_i > 0} \sqrt{p_i} |i\rangle_R |i\rangle_{R_p}$ and set $H_{R_p}$ on $R_p$ by $(H_{R_p})_{ji} = \frac{2\sqrt{p_i p_j}}{p_i + p_j}(H_R)_{ij}$ on $\operatorname{supp}(\xi_n)$, achieving $4\operatorname{Var}_{|\Omega\rangle}(H_R \otimes I_{R_p} - I_R \otimes H_{R_p}) = \mathcal{F}(\xi_n, H_R)$. Purify $\gamma_L$ to $|\tilde\gamma_L\rangle = Z_L^{-1/2}\sum_b e^{-\beta e_b/2}|b\rangle_L |b\rangle_{L_p}$ with $H_{L_p} = -H_L$, so $(H_L + H_{L_p})|\tilde\gamma_L\rangle = 0$. Setting $|\Gamma\rangle = |\tilde\gamma_L\rangle \otimes |\Omega\rangle$, $H_{\mathrm{in}} = H_L + H_{L_p} + H_R - H_{R_p}$, and $H_{\mathrm{out}} = H_{L'} + H_{R'} + H_{L_p} - H_{R_p}$, we have $V_0 := \operatorname{Var}_{|\Gamma\rangle}(H_{\mathrm{in}}) = \mathcal{F}(\xi_n, H_R)/4$, and $(U \otimes I_{L_p R_p})$ intertwines $H^{(n)} + H_{\mathrm{in}}$ with $H'^{(n)} + H_{\mathrm{out}}$.

Apply the simulator to the entangled input $|\psi\rangle = (|0^{\otimes n}\rangle|0\rangle_T + |1^{\otimes n}\rangle|1\rangle_T)/\sqrt{2}$, whose ideal output $|\Phi_{\mathrm{id}}\rangle = (|0^{\otimes n}\rangle|0\rangle_T + |\psi_q^{\otimes n}\rangle|1\rangle_T)/\sqrt{2}$ is pure on $B^n T$. Let $|\alpha\rangle = (U \otimes I)|0^{\otimes n}, \Gamma\rangle$ and $|\beta\rangle = (U \otimes I)|1^{\otimes n}, \Gamma\rangle$. By Fuchs–van de Graaf and Uhlmann's theorem, there exists a single unit vector $|\alpha_0\rangle$ on $L'R'L_p R_p$ with $\operatorname{Re}\langle \Phi_{\mathrm{id}}, \alpha_0 | \Phi_{\mathrm{out}}\rangle \ge \sqrt{1 - \varepsilon/2} \ge 1 - \varepsilon/2$, hence $\operatorname{Re}\langle 0^{\otimes n}, \alpha_0 | \alpha\rangle \ge 1 - \varepsilon$ and $\operatorname{Re}\langle \psi_q^{\otimes n}, \alpha_0 | \beta\rangle \ge 1 - \varepsilon$. For pure states, $D_{\mathrm{tr}}(|u\rangle, |v\rangle) = \sqrt{1 - |\langle u|v\rangle|^2} \le \sqrt{2\varepsilon}$.

Let $p_{\mathrm{in}}$ be the distribution of $H_{\mathrm{in}} - \mu$ on $|\Gamma\rangle$ ($\mu = \langle\Gamma|H_{\mathrm{in}}|\Gamma\rangle$, variance $V_0$), and let $p_0$ be the distribution of $H_{\mathrm{out}} - \mu + nc$ on $|\alpha_0\rangle$. By exact energy conservation, measuring $H'^{(n)} + H_{\mathrm{out}} - \mu$ gives $p_{\mathrm{in}}$ on $|\alpha\rangle$ and $p_0$ on $|0^{\otimes n}, \alpha_0\rangle$; measuring $H'^{(n)} + H_{\mathrm{out}} - \mu - n(2q-1)\Delta$ gives $p_{\mathrm{in}}$ on $|\beta\rangle$ and $p_0 * \mu_q^{*n}$ on $|\psi_q^{\otimes n}, \alpha_0\rangle$, where $\mu_q$ puts probability $q$ at $+2(1-q)\Delta$ and $1-q$ at $-2q\Delta$ (mean $0$, variance $4q(1-q)\Delta^2$). By data processing of trace distance under energy measurement and the triangle inequality:
$$
\mathrm{TV}(p_{\mathrm{in}}, p_0) \le \sqrt{2\varepsilon}, \qquad
\mathrm{TV}(p_0, p_0 * \mu_q^{*n}) \le 2\sqrt{2\varepsilon}.
$$
Let $\varphi_p(t) = \mathbb{E}_p[e^{itX}]$. Since $\cos u \ge 1 - u^2/2$ for all $u \in \mathbb{R}$, $\operatorname{Re}\varphi_{p_{\mathrm{in}}}(t) \ge 1 - t^2 V_0/2$, hence $|\varphi_{p_0}(t)| \ge \operatorname{Re}\varphi_{p_0}(t) \ge 1 - t^2 V_0/2 - 2\sqrt{2\varepsilon}$. Meanwhile,
$$
|\varphi_{p_0}(t)|\bigl(1 - |\varphi_{\mu_q}(t)|^n\bigr)
\le \bigl|\varphi_{p_0}(t) - \varphi_{p_0}(t)\varphi_{\mu_q}(t)^n\bigr|
\le 2\,\mathrm{TV}(p_0, p_0 * \mu_q^{*n}) \le 4\sqrt{2\varepsilon}.
$$
Rescale $\Delta = 1$ (so $V_0 \mapsto V_0/\Delta^2$). For $\varepsilon \le 10^{-4}$, $2\sqrt{2\varepsilon} \le 0.02829$ and $0.5 - 2\sqrt{2\varepsilon} = 0.47172\ldots > 0.47$.

*Case $q = 1/2$ (all $n \ge 1$):* Here $|\varphi_{\mu_{1/2}}(t)| = |\cos t|$. If $V_0 < 1$, choosing $t = 1/2$ gives $\operatorname{Re}\varphi_{p_0}(1/2) \ge 7/8 - 2\sqrt{2\varepsilon}$ and $1 - |\cos(1/2)|^n \ge 1 - \cos(1/2)$, so LHS $> (0.875 - 2\sqrt{2\varepsilon})(1 - \cos(1/2)) > 0.103 > 4\sqrt{2\varepsilon}$, contradiction. If $1 \le V_0 < n$, choose $t = 1/\sqrt{V_0} \in (0, 1]$: then $\operatorname{Re}\varphi_{p_0}(t) > 0.47$ and $\cos t \le e^{-t^2/2}$ gives $1 - (\cos t)^n \ge 1 - e^{-n/(2V_0)} > 1 - e^{-1/2} = 0.3935 > 4\sqrt{2\varepsilon}/0.47 = 0.1204$, contradiction. Thus $V_0 \ge n$, and at $t = 1/\sqrt{V_0} \le 1$ concavity of $1 - e^{-x/2}$ on $[0, 1]$ gives
$$
0.47\,(1 - e^{-1/2})\,\frac{n}{V_0} \le 4\sqrt{2\varepsilon}
\implies \mathcal{F}(\xi_n, H_R) = 4V_0\Delta^2 \ge \frac{0.47(1 - e^{-1/2})}{\sqrt{2}}\,\Delta^2\,\frac{n}{\sqrt{\varepsilon}}.
$$

*Case general $q \in (0, 1)$ ($v_q := 4q(1-q)$, $v_q n \ge 4/\pi^2$):* Without using $|\cos t|$, the exact identity $|\varphi_{\mu_q}(t)|^2 = 1 - v_q\sin^2 t$ and $|\sin t| \ge 2|t|/\pi$ on $|t| \le \pi/2$ imply
$$
|\varphi_{\mu_q}(t)|^n \le \left(1 - \frac{4}{\pi^2} v_q t^2\right)^{n/2} \le \exp\!\left(-\frac{2}{\pi^2} v_q n t^2\right) \qquad (|t| \le \pi/2).
$$
Set $t = \min(1/\sqrt{V_0},\, \pi/2) \in (0, \pi/2]$. Then $t^2 V_0 \le 1$, so $\operatorname{Re}\varphi_{p_0}(t) > 0.47$ and hence
$$
1 - \exp\!\left(-\frac{2}{\pi^2} v_q n t^2\right) \le 1 - |\varphi_{\mu_q}(t)|^n \le \frac{4\sqrt{2\varepsilon}}{0.47} \le 0.1204 < 1 - e^{-2/\pi^2} = 0.1834.
$$
If $V_0 < 4/\pi^2$, then $t = \pi/2$ and $\frac{2}{\pi^2} v_q n t^2 = \frac{1}{2} v_q n \ge \frac{2}{\pi^2}$ (since $v_q n \ge 4/\pi^2$), contradicting the inequality above. If $4/\pi^2 \le V_0 < v_q n$, then $t = 1/\sqrt{V_0}$ and $\frac{2}{\pi^2} v_q n t^2 = \frac{2}{\pi^2}\frac{v_q n}{V_0} > \frac{2}{\pi^2}$, again a contradiction. Therefore $V_0 \ge v_q n \ge 4/\pi^2$, so $t = 1/\sqrt{V_0} \le \pi/2$, $x := v_q n / V_0 \in (0, 1]$, and concavity of $1 - e^{-(2/\pi^2)x}$ on $[0, 1]$ gives
$$
0.47\,\bigl(1 - e^{-2/\pi^2}\bigr)\,\frac{v_q n}{V_0} \le 4\sqrt{2\varepsilon}
\implies \mathcal{F}(\xi_n, H_R) = 4V_0\Delta^2 \ge \frac{0.47(1 - e^{-2/\pi^2})}{\sqrt{2}}\,4q(1-q)\Delta^2\,\frac{n}{\sqrt{\varepsilon}}. \quad \square
$$

**(b) Exact matching upper bound for $q = 1/2$ (simultaneous with $w_n \to R_* = C = c$).** Consider $\Phi_{2,1/2,\Delta,c}$ (take $\Delta = 1$ without loss of generality by scaling all energies by $\Delta$, and supply the constant shift $nc$ by a deterministic zero-QFI battery $R_1$ dropping from energy $nc$ to $0$). Let $B_k$ be the distribution of $\sum_{j=1}^k R_j$ ($R_j \in \{-1, +1\}$ i.i.d. uniform), and let $p_V(h) = Z_V^{-1} e^{-h^2/(2V)}$ on $[-M_0, M_0] \cap \mathbb{Z}$ with $M_0 = \lceil\sqrt{2V\log(100n/\varepsilon)}\rceil + n$. Initialize $R_2$ (carrier $[-M_0 - n, M_0 + n]$, Hamiltonian $H_{R_2} = \operatorname{diag}(-M_0-n, \ldots, M_0+n)$) in the pure discrete-Gaussian ladder state
$$
|\gamma_V\rangle = \sum_{h=-M_0}^{M_0} \sqrt{p_V(h)}\,|h\rangle.
$$
For each computational input $x \in \{0, 1, 2\}^n$, let $k(x) = |\{i: x_i \in \{1, 2\}\}|$, let $e_i(x) = \mathbf{1}_{x_i = 2}$, and decompose the ideal energy-eigenstate superposition on $B^n$ as $\bigotimes_{i: x_i=0}|0\rangle \bigotimes_{i: x_i=1}|+_{12}\rangle \bigotimes_{i: x_i=2}|-_{12}\rangle = \sum_m \sqrt{B_{k(x)}(m)}\,|\varphi_m(x)\rangle$, where $H_B^{(n)}|\varphi_m(x)\rangle = m|\varphi_m(x)\rangle$ (for $c=0$). Notice $\{|\varphi_m(x), e(x)\rangle\}$ are **mutually orthonormal** across all $(x, m)$! Define the **exact energy-conserving isometry** $U: A^n \otimes R_1 \otimes R_2 \to B^n \otimes E^n \otimes R_1 \otimes R_2$ ($H_E = 0$) by
$$
U\bigl(|x\rangle_{A^n}|nc\rangle_{R_1}|E\rangle_{R_2}\bigr)
= \sum_m \sqrt{B_k(m)}\,|\varphi_m(x), e(x)\rangle_{B^n E^n}\,|0\rangle_{R_1}
\otimes \sqrt{\frac{p_{V-k}(E-m)}{(B_k * p_{V-k})(E)}}\,|E-m\rangle_{R_2}
$$
(where $(B_k * p_{V-k})(E) > 0$, completing arbitrarily within each energy sector to a full unitary). Exact isometry ($U^\dagger U = I$) follows immediately from $\sum_m B_k(m) p_{V-k}(E-m)/(B_k * p_{V-k})(E) = 1$, and exact energy conservation holds term by term since $0 + nc + E = (nc + m) + 0 + (E - m)$.

Define $|\alpha_k\rangle = \sum_E \sqrt{(B_k * p_{V-k})(E)}\,|E\rangle$ and $\delta_k = \||\alpha_k\rangle - |\gamma_V\rangle\| = \sqrt{2(1 - \mathrm{BC}(p_V, B_k * p_{V-k}))}$. Notice $U$ maps $|x, nc, \alpha_k\rangle$ **exactly** to $(V_2^{\otimes n}|x\rangle) \otimes |0, \gamma_{V-k}\rangle$. Splitting $|\gamma_V\rangle = |\alpha_k\rangle + (|\gamma_V\rangle - |\alpha_k\rangle)$ and applying the Schur-multiplier decomposition to $G_{k, k'} = \langle\gamma_{V-k'}|\gamma_{V-k}\rangle = 1 + \langle\gamma_V|e_k\rangle + \langle e_{k'}|\gamma_V\rangle + \langle e_{k'}|e_k\rangle$ (with $|e_k\rangle = |\gamma_{V-k}\rangle - |\gamma_V\rangle$, $\||e_k\rangle\|^2 = 2(1 - \langle\gamma_V|\gamma_{V-k}\rangle)$) yields the exact diamond-norm bound
$$
\bigl\|\widetilde{\mathcal{V}}_n - V_2^{\otimes n}\bigr\|_\diamond
\le 2\max_{0\le k\le n}\delta_k + 4\max_{0\le k\le n}\bigl(1 - \langle\gamma_V|\gamma_{V-k}\rangle\bigr).
$$
**(c) Exact Hubbard–Stratonovich $\chi^2$ identity and Poisson summation.** For the continuous comparison $q_k = B_k * \mathcal{N}(0, V-k)$ vs $p = \mathcal{N}(0, V)$ ($k < V/2$), completing the square in the Gaussian integral $\int q_k^2/p$ and applying two Hubbard–Stratonovich Gaussians yields the exact identity (verified to relative error $2.4\times 10^{-11}$–$2.7\times 10^{-7}$ across $k \in \{1, 2, 5, 10, 20\}$ in `scripts/prove_theorem_3.py`):
$$
\chi^2(q_k \,\|\, p)
= \mathbb{E}_{u, v \overset{\text{i.i.d.}}{\sim} \mathcal{N}(0,\, 1/(2V))}\!\bigl[R(u, v)^k\bigr] - 1, \qquad
R(u, v) = \frac{\cosh(2u) + \cos(2v)}{2\,e^{u^2 - v^2}}.
$$
Expanding $R(u, v) = 1 + c_4(u, v) + \cdots$ with $c_4(u, v) = -(u^4 + v^4)/6 + u^2 v^2$, we have $\mathbb{E}[c_4(Z_1, Z_2)^2] = 16/3$, yielding the exact leading asymptotic $\chi^2(q_k \| p) \sim \frac{1}{6}(k/V^2)^2$ and hence $\delta_k \le \sqrt{\chi^2(q_k \| p)} \sim \frac{1}{\sqrt{24}}(k/V^2) = 0.20412415\,(k/V^2)$ (matching 80-dps discrete calculations to 6 digits at $n = 100, V = 10^4$: ratio `0.20412445`!). Globally, $\cosh(2u) \le e^{2u^2}$ and $\cos(2v) \le 1$ give $0 \le R(u, v) \le e^{u^2 + v^2}$ for all $(u, v) \in \mathbb{R}^2$, bounding the tail $\max(|u|,|v|) > 1/2$ by $2\sqrt{2}\,e^{-V/8}$ for $V \ge 4k$. The discrete-to-continuous Poisson summation discrepancy is at most $2 e^{-2\pi^2 V}/(1 - e^{-2\pi^2 V})$ ($3.76\times 10^{-86} < 10^{-85}$ at $V = 10$, verified at 130 dps). Meanwhile,
$$
1 - \langle\gamma_V|\gamma_{V-k}\rangle = 1 - \left(1 - \frac{k^2}{(2V-k)^2}\right)^{1/4} + O(e^{-2\pi^2 V}) = \frac{k^2}{16 V^2} + O\!\left(\frac{k^3}{V^3}\right).
$$
Choosing $V = \kappa n/\sqrt{\varepsilon}$ (e.g., $\kappa = 1$ gives $4(1/16)(n/V)^2 + 2(1/\sqrt{24})(n/V^2) = \frac{1}{4}\varepsilon + \frac{0.408\varepsilon}{n} \le 0.661\varepsilon$ at $n = 1$ and $0.257\varepsilon$ at $n = 100$, and $\kappa = 2$ gives $\le 0.17\varepsilon$!) yields $\|\widetilde{\mathcal{V}}_n - V_2^{\otimes n}\|_\diamond \le \varepsilon/2$ for all $n \ge 1$ and $\varepsilon$ small, with $\mathcal{F}(|\gamma_V\rangle, H_{R_2}) \le 4\Delta^2 V = O(\Delta^2 n/\sqrt{\varepsilon})$.

Finally, apply PCR-343's Section 4 coherent position decoder $U_{\mathrm{dec}}$ to $B^n E^n$ with $G = 0$ ($h = \log 2$), leaving $R_1, R_2$ untouched: $U_{\mathrm{dec}}$ adds error $\mathrm{poly}(n) e^{-c_s n} \le \varepsilon_n/2$ (for any $\log(1/\varepsilon_n) = o(n)$ via decreasing slack $s$), debits $R_1$ by $nc$, debits $R_2$ by $\Delta\operatorname{Tr}[(H'^{(n)} - ncI)(\widetilde\Phi_n(\rho_n) - \Phi_2^{\otimes n}(\rho_n))] + O(\log(M_0+n)) = o(n)$, and debits $E^n, J$ by $2sn/\beta + o(n)$, yielding $\limsup w_n \le c + 2s/\beta \to c = R_* = C$. $\square$

*Skewed $q \ne 1/2$ note:* Nonzero third cumulant $\kappa_3 = 8q(1-q)(1-2q)\Delta^3$ yields $\delta_k \sim |\kappa_3| n / (\sqrt{24} V^{3/2}) = O(\varepsilon^{3/4}/\sqrt{n})$, which stays below $\varepsilon$ whenever $\varepsilon \ge n^{-2}$ (verified in `data/results_t3.json`).  
*Negative control:* Dephasing $|\gamma_V\rangle$ in time to $L^2 = 4V = \Theta(n/\sqrt{\varepsilon})$ gives trace distance $1 - \mathbb{E}_t[\cos(t)^{2n}] = \Theta(\sqrt{\varepsilon}) \gg \varepsilon$, confirming that purity/time-coherence of $|\gamma_V\rangle$ is essential to beat PCR-343's $O(n/\varepsilon)$ mixed-clock bound.

---

## 4. Theorem 4 — Sharp $\Theta(n)$ Coherence Scaling (Zero $\varepsilon$-Dependence) for $\Phi_p$

For $0 < p \le 1$, $\Delta > 0$, $\beta > 0$, consider the qubit channel with $H = H' = (\Delta/2)Z$:
$$
\Phi_p(\rho) = (1 - p)\rho + p\,|+\rangle\langle +|\operatorname{Tr}(\rho).
$$
Take the Stinespring dilation $V_p: A \to B \otimes F \otimes S$ ($H_F = 0, H_S = (\Delta/2)Z$) given by
$$
V_p|a\rangle = \sqrt{1-p}\,|a\rangle_B|0\rangle_F|+\rangle_S + \sqrt{p}\,|+\rangle_B|1\rangle_F|a\rangle_S.
$$

**Theorem 4.** $\Phi_p$ is non-time-covariant, satisfies $a_* = 0$ and $R_* = C(p, \beta, \Delta)$, and passes all moment orders $m \ge 1$ with $C(u) = |0\rangle\langle 0|_F \otimes I_S + |1\rangle\langle 1|_F \otimes e^{uH_S}/\cosh(u\Delta/2) \succ 0$ for all $u \in \mathbb{R}$. Moreover, for every sequence $\varepsilon_n \downarrow 0$ with $\log(1/\varepsilon_n) = o(n)$ (and even exact $\varepsilon_n = 0$ at $p = 1$):
$$
\mathcal{F}(\xi_n, H_R) = \Theta(n\Delta^2)
$$
suffices and is necessary simultaneously with $w_n \to C(p, \beta, \Delta) = R_*$.

*Proof.* **Algebra:** $D = \Phi_p^*(H') - H = -(p\Delta/2)Z$. Setting $G = I_F \otimes (\Delta/2)Z_S$ (the exact physical Hamiltonian of $E = F \otimes S$!), the cross terms vanish because $\langle 0|1\rangle_F = 0$, giving $\Psi_p^*(G) = (1-p)\langle+|Z|+\rangle I + p(\Delta/2)Z = -D$. Hence $D + \Psi_p^*(G) = 0$, $A_G = 0$, $B_G = C(p, \beta, \Delta) = R_*$, and $h = \log(4\cosh(\beta\Delta/2)) - \beta C(p, \beta, \Delta) \ge \log 2 > 0$ (since $C(p, \beta, \Delta) \le C(1, \beta, \Delta) = \beta^{-1}\log(2\cosh(\beta\Delta/2))$).

**Upper bound:** Initialize $R = F^n S^n$ in $\xi_n = (\sqrt{1-p}|0\rangle_F + \sqrt{p}|1\rangle_F)^{\otimes n} \otimes |+\rangle_S^{\otimes n}$. Then $S(\xi_n) = 0$, $\langle H_R\rangle = 0$, and $\mathcal{F}(\xi_n, H_R) = 4n\operatorname{Var}(|+\rangle, (\Delta/2)Z) = n\Delta^2 = \Theta(n)$. Applying the controlled-$\mathrm{SWAP}(A_k, S_k)$ conditioned on $F_k = 1$ commutes exactly with $H_A + H_F + H_S$ and prepares $V_p^{\otimes n}\rho_n (V_p^{\otimes n})^\dagger$ on $B^n (FS)^n$ with **zero error**. Then apply PCR-343's Section 4 coherent position decoder $U_{\mathrm{dec}}$ with $G = H_F + H_S$ (no clock needed!), resetting $E^n = (FS)^n$ to $\gamma_G^{\otimes n}$ and $J$ (size $M = \lfloor e^{n(h-2s)}\rfloor$) to $|1\rangle\langle 1|$ with error $\mathrm{poly}(n)e^{-c_s n} \le \varepsilon_n$. The net debit per copy is $\beta^{-1}(\log Z_G - h + 2s) + o(1) = C(p, \beta, \Delta) + 2s/\beta + o(1) \to R_*$. At $p = 1$, $F$ is unnecessary and swapping $A^n$ with $|+\rangle^{n}$ followed by thermalizing $R$ to $\gamma_H^{\otimes n}$ achieves $w_n = C(1, \beta, \Delta)$ and $\varepsilon_n = 0$ literally for every $n \ge 1$.

**Lower bound:** On input $|0^{\otimes n}\rangle$, $\Phi_p(|0\rangle\langle 0|) = (1-p)|0\rangle\langle 0| + p|+\rangle\langle +|$. Under time evolution $e^{-it(\Delta/2)Z}$, $\operatorname{Tr}[\sigma_y \tau_t] = p\sin(t\Delta)$ and $\operatorname{Var}(\sigma_y) \le 1$. For $S_n = n^{-1}\sum_{k=1}^n \sigma_{y,k}$ and threshold test $Q = \mathbf{1}_{S_n \ge p\sin(t\Delta)/2}$ at $t = 4/(p\Delta\sqrt{n})$ (where $\sin(t\Delta)/(t\Delta) = 1 - O(1/n)$ for $n > 16/p^2$), Chebyshev gives $p_{\mathrm{id}}(0) \le 4/(n p^2\sin^2(t\Delta)) = \frac{1}{4} + O(1/n)$ and $p_{\mathrm{id}}(t) \ge \frac{3}{4} - O(1/n)$. Integrating $|\partial_t \arcsin\sqrt{p_{\mathrm{act}}(t)}| \le \sqrt{\mathcal{F}(\xi_n, H_R)}/2$ from $0$ to $t$ yields
$$
\mathcal{F}(\xi_n, H_R) \ge \left(\frac{2}{t}\right)^2 \bigl(\arcsin\sqrt{3/4 - \varepsilon_n/2 - O(1/n)} - \arcsin\sqrt{1/4 + \varepsilon_n/2 + O(1/n)}\bigr)^2
= \frac{\pi^2}{144}\,p^2\Delta^2 n - O(\varepsilon_n n + 1) = \Omega(n). \quad \square
$$

A secondary unequal-output-variance example ("Test C": $V|0\rangle = |+\rangle|0\rangle, V|1\rangle = |\psi_1\rangle|1\rangle$ with $|\psi_1\rangle = (|0\rangle + \sqrt{3}|1\rangle)/2$ on qutrit carriers with $|{\mathrm{vac}}\rangle$ at energy $0$) is also verified in `scripts/prove_theorem_4.py` (`data/results_t4.json`), confirming $\mathcal{F} = 7n = \Theta(n)$ and $C = R_* = 1/2$.

---

## 5. Theorem 5 — Complete Taxonomy and No-Universal-Exponent Corollary

Combining PCR-343 (credited) with Theorems 1, 3, and 4 establishes:

| Regime | $R_*$ vs $C$ | Initial QFI $\mathcal{F}(\xi_n, H_R)$ | Status |
|---|---|---|---|
| **I:** $a_* > 0$ | $R_* > C$ or $R_* = C$ (Thm 1) | $\Theta(n^2/\varepsilon_n)$ | PCR-343 + Thm 1 split |
| **IIa:** $a_* = 0$, non-cov., $b_* > 0$ ($\Phi_{2,1/2,\Delta,c}$) | $R_* = C = c$ | **$\Theta(\Delta^2 n / \sqrt{\varepsilon_n})$** | **Proved (Thm 3)** |
| **IIb:** $a_* = 0$, non-cov., all-order ($\Phi_p$, Test C) | $R_* = C$ | **$\Theta(n\Delta^2)$** (even $\varepsilon = 0$ at $p = 1$) | **Proved (Thm 4)** |
| **IIc:** $a_* = 0$, general remaining (e.g., $X$-amp-damp) | $R_* = C$ | $\Omega(n)$ to $O(n/\varepsilon_n)$ | **OPEN** |
| **III:** Time-covariant | $R_* = C$ | $0$ | PCR-343 / FBB21 |

**Corollary (No Universal $a_* = 0$ Exponent).** Even at fixed dimension $d = 3$, fixed $C = R_* = c > 0$, and subexponentially vanishing $\varepsilon_n$, the hypothesis "$a_* = 0$ and $\Phi$ is not time-covariant" does **not** fix a unique exponent $\alpha$ in $\mathcal{F} = \Theta(n\varepsilon_n^{-\alpha})$: Theorem 4 realizes $\alpha = 0$ (embed $\Phi_p$ into $\mathbb{C}^3$ with a trivial decoupled state and shift $H' \mapsto H' + c_0 I$ to match any desired $c > 0$), while Theorem 3 realizes $\alpha = 1/2$ (and $a_* > 0$ realizes $\alpha = 1$ in PCR-343).

For **$X$-amplitude damping** ($K_0 = |+\rangle\langle+| + \sqrt{1-\gamma}|-\rangle\langle-|, K_1 = \sqrt{\gamma}|+\rangle\langle-|$, $H = H' = Z$), $\ker\Psi = \{0\}$ forces $a_* = 0$ and $R_* = C$ automatically, and SymPy solves $V^\dagger(e^{uZ}\otimes C(u))V = e^{uZ}$ in closed form with $C(u) \succ 0$ for all $u \in \mathbb{R}$ and $C'(0) = \frac{1-\sqrt{1-\gamma}}{\sqrt{\gamma}}X$ (at $\gamma = 1/2$, $\det C(u) \to 0$ and $\operatorname{Tr} C(u) \to 4 - 2\sqrt{2}$ as $u \to \infty$). Determining whether $X$-amplitude damping achieves $\Theta(n)$ or requires $\omega(n)$ coherence simultaneously with $w_n \to R_* = C$ remains an appealing open sub-problem.

---

## 6. Honest Scope and Open Questions

This submission is strictly a **partial result** on PC-1727:
1. Building on PCR-343's primal attainability equivalence (Sec. 1) and $a_* = 0 \implies R_* = C$ result (Sec. 6), it completes the characterization of when $R_* = C$ via dual KKT/superdifferential conditions and the full-rank converse (Theorem 1), and gives the exact free-energy/asymmetry decomposition and second-law accounting (Theorem 2).
2. It breaks open the $\Omega(n)$-to-$O(n/\varepsilon)$ gap left by PCR-343 by proving exact $\Theta(\Delta^2 n / \sqrt{\varepsilon})$ scaling for $\Phi_{2,1/2,\Delta,c}$ (Theorem 3, saving $1/\sqrt{\varepsilon}$ over PCR-343's $O(n/\varepsilon)$ bound) and exact $\Theta(n)$ scaling for $\Phi_p$ and Test C (Theorem 4).
3. It remains **open** to determine the exact sharp $(n, \varepsilon)$ QFI scaling for *every* arbitrary finite-dimensional $a_* = 0$ non-covariant channel (specifically: proving the general $b_* > 0$ upper bound, checking $k \ge 3$ sub-regimes when $b_* = 0$ and $M_3$ fails, and handling general all-order consistent channels with injective $\Psi$ like $X$-amplitude damping simultaneously with $w_n \to C$).
4. In our primary-source audit (`scripts/audit_literature.py`), `AUD-10` flags a bibliographic volume typo on the PC-1727 listing page: Faist, Berta & Brandão (2021), *Commun. Math. Phys.*, pp. 1709–1750 is listed as volume **386**, whereas Crossref DOI `10.1007/s00220-021-04107-w` and Zhang (2026) ref. [4] report volume **384**.
