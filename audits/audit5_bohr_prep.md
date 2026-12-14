# Red-Team Audit 1 (`bohr-preparer`): Bohr Regularity, Preparation, Diagonal Stop & Autocorrelation Moment

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk).

**Scope audited (read-only):**
- [`cycle5_fifth_root.md`](../supplement/cycle5_fifth_root.md) (§§1–2)
- [`fifth_root.tex`](../paper/fifth_root.tex) (§§2–3: `def:bohr`, `lem:bohr-reg`, `lem:prep`, `lem:boost`)

**Verification artifact (exact rational / finite-group checks, zero floats):**
- [`audit5_bohr_prep.py`](../checks/audit5_bohr_prep.py) — passes cleanly under `python -B erdos142/audit5_bohr_prep.py` (`ALL AUDIT5 BOHR_PREP TESTS PASSED`).

---

## Overall Verdict

**NO MATHEMATICAL BREAKS OR COUNTEREXAMPLES FOUND** in §§1–2 of `cycle5_fifth_root.md` or §§2–3 of `fifth_root.tex`. Every inequality, constant, edge case, odd-order non-cyclic abelian group step, and Fourier-positivity / moment argument holds unconditionally as written. Three minor expositional observations (zero impact on correctness) are recorded below.

---

## 1. Bohr Conventions & Regularity (`cycle5_fifth_root.md` §1 / `fifth_root.tex` §2)

| Claim / Step | Audit Result | Edge Cases & Proof Verification |
|---|---|---|
| Group & Fourier conventions | **PASS** | $G$ finite abelian of odd order $n$; $x \mapsto 2x$ is bijective with inverse $x \mapsto \frac{n+1}{2}x$, so $(2^{-1}g)(x) = g(x/2) \in \widehat{G}$ and $2B = B(2^{-1}\Lambda, r)$ has identical rank, cardinality, and regularity as $B$. Valid for non-cyclic odd abelian groups. |
| Volume bound $\|B\| \ge n(r/8)^d$ | **PASS** | Checked for all $r \in (0, 1]$ and $d \ge 1$ (including $r = 1$, small $r$, $d = 1$, and $\Lambda$ with repetitions or trivial character only). Because $8 - 2\pi > 1 \ge r$, $\lceil 2\pi / r \rceil < 2\pi/r + (8 - 2\pi)/r = 8/r$ holds strictly for all $r \in (0, 1]$. Chord $\le$ arc length $\le r$ gives $\|1 - g(x - x_0)\| \le r$. |
| Doubling/quartering bound $\|B_2\| \le 26^d \|B_{1/4}\|$ | **PASS** | For $\|t\| \le \pi$, $\|1 - e^{it}\| = 2\sin(\|t\|/2) \ge (2/\pi)\|t\|$, so $\|1 - e^{it}\| \le 2r \implies \|t\| \le \pi r$ (including at $r=1$ where $2r = 2$ and $\|t\| \le \pi$). Partitioning $[-\pi r, \pi r]$ into $\lceil 8\pi \rceil = 26$ intervals of length $\le r/4$ gives $\|1 - g(x-x_0)\| \le \|t - t_0\| \le r/4$ by $1$-Lipschitzness of $e^{it}$, regardless of $r \in (0,1]$. |
| Regularity existence on $[r/2, r]$ | **PASS** | Tested all edge cases: **(i) $u = 1/(100d)$ ($x=1$)**: $\ln(1+x) \ge x\ln 2$ holds at $x=1$ with equality ($\ln 2$), $\ln(1+u) \le u$, and $100\ln 2 > 60$. **(ii) Negative $u$ and $x=1$**: $0 \in B_{e^t(1+u)}$ prevents $\|B_{e^t(1+u)}\|/\|B_{e^t}\| = 0$, so $1 - \|B_{e^t(1+u)}\|/\|B_{e^t}\| > x$ is impossible at $x=1$; hence $x < 1$, $-\ln(1-x) \ge x$, and $-\ln(1-\|u\|) \le \|u\|/0.99$ (for $\|u\| \le 1/100$), giving factor $99 > 60$. **(iii) Jump discontinuities of $\phi(t) = \ln\|B_{e^t}\|$**: enlarging each closed segment $I_t = [a_t, b_t]$ (length $l$) to open $J_t = (a_t - l/2, b_t + l/2)$ (length $2l$) ensures $I_t$ lies strictly inside $J_t$, so for pairwise disjoint open $J_{t_i} = (c_i, d_i)$ ordered $d_i \le c_{i+1}$, monotonicity gives $\phi(b_i) \le \phi(d_i) \le \phi(c_{i+1}) \le \phi(a_{i+1})$ even if $\phi$ jumps at $d_i = c_{i+1}$. **(iv) Boundary containment**: $t \in [-\ln 2, 0]$ has distance $\ln 2$ to both endpoints of $[-\ln 4, \ln 2]$, while $J_t$ extends at most $\frac{3}{2}l \le \frac{3}{198} < \ln 2$ from $t$. **(v) Greedy Vitali**: any intersecting interval of half-length $l \le l_k$ lies inside the triple expansion $(m_k - 3l_k, m_k + 3l_k)$ of length $6l_k$, giving $\sum l_i \ge (\ln 2)/6$ and $d\ln 26 > 10d\ln 2$ ($26 < 1024$). |

**Verified in [`audit5_bohr_prep.py`](../checks/audit5_bohr_prep.py):**
- Exact rational bounds on $\pi, \ln 2, \ln 26, \ln(1+x)$ (`test_analytic_inequalities_sec1`).
- Explicit finite-group tests (`test_bohr_lemma_on_groups`) on $\Z/15\Z$, $(\Z/3\Z)^3$, $\Z/5\Z \times \Z/15\Z$ (with repeated character), $\Z/25\Z$, $\Z/7\Z$ (with jump discontinuity inside $[1/2, 1]$), and $\Z/27\Z$ (with $d=1$ trivial character and small $r = 1/1000$ where $B = \{0\}$).

---

## 2. Preparation & Diagonal Stop (`cycle5_fifth_root.md` §2 / `fifth_root.tex` §3 `lem:prep`)

| Claim / Step | Audit Result | Edge Cases & Proof Verification |
|---|---|---|
| Regular dilations $B_1^*, B_2^*$ at $[\lambda/2, \lambda]$ | **PASS** | $\lambda = 10^{-12}/(d+1) \le 1/(100d)$ for all $d \ge 1$. Each dilation reduces radius by $\le \lambda < 1$, keeping radii in $(0,1]$ so `lem:bohr-reg`(2) applies cleanly. At step $t=0$ ($B^{(0)} = G = B(\{1\}, 1)$), $B_1^* = B_2^* = G$ as sets and regularity holds trivially. |
| Slice averaging over $B_{1+\lambda}$ | **PASS** | Since $B_1^* \subseteq B_\lambda$ and $B_2^* \subseteq (B_1^*)_\lambda \subseteq B_{\lambda^2} \subseteq B_\lambda$, for every $a \in A \subseteq B$ and $b \in B_i^*$, $a - b \in B + B_\lambda \subseteq B_{1+\lambda}$. Thus all translates intersecting $A$ are summed over $x \in B_{1+\lambda}$, yielding $\E_{x \in B_{1+\lambda}} \delta_i(x) = \alpha \|B\|/\|B_{1+\lambda}\| \ge \alpha/(1+10^{-10})$. |
| Lower bounds on $a, \gamma$ | **PASS** | If Case (1) fails ($\delta_i(x) < (1+2^{-12})\alpha$ everywhere), a center $x_0 \in B_{1+\lambda}$ attaining at least the mean sum gives $\delta_i(x_0) > \left(\frac{2}{1+10^{-10}} - 1 - 2^{-12}\right)\alpha > (1 - 2^{-11})\alpha$. Since $\alpha \ge \alpha_0$, $a, \gamma > 0$ and $\ln(1/a), \ln(1/\gamma) < \ln(2/\alpha_0) \le M$ (including $\alpha_0 = 1$ where $M=2$). |
| Case (2a) diagonal stop $\|B_2^*\| \le 2/(a\gamma)$ | **PASS** | $\langle \mu_{A'} * \mu_{A'}, \mu_C \rangle = \frac{n}{a^2\|B_1^*\|^2 \gamma \|B_2^*\|} \#\{(x,z)\in (A')^2 : x+z \in 2(A' \cap B_2^*)\}$. By 3-AP-freeness of $A'$, every counted pair satisfies $x = z$, so there are at most $\|A'\| = a\|B_1^*\|$ pairs. With $\beta = \|B_1^*\|/n$, $\ge 1/(2\beta)$ forces $\|B_2^*\| \le 2/(a\gamma)$. Works for small $\|B_1^*\|, \|B_2^*\|, \|A'\|$ (if $\|A'\|=1$, $\gamma > 0 \implies A' \cap B_2^* \neq \emptyset$, forcing Case (2a) immediately; if $\|B_1^*\|=1$, $\|A'\|=1$ and Case (2a) triggers). |

**Verified in [`audit5_bohr_prep.py`](../checks/audit5_bohr_prep.py):**
- Exact rational inequality $\frac{2}{1+10^{-10}} - (1+2^{-12}) > 1 - 2^{-11}$ (`test_analytic_inequalities_sec2`).
- Exact slice-averaging identity on non-cyclic $(\Z/3\Z)^3$ with $A = \{0,1\}^3$ and nontrivial Bohr set $B$; Case (2a) diagonal stop on $\Z/13\Z$; and explicit counterexample on $\Z/21\Z$ showing $\|B_2^*\| \le 2/(a\gamma)$ fails when $A$ is not 3-AP-free (`test_prep_and_diagonal_stop`).

---

## 3. Correlation Moment & Gram Kernel (`cycle5_fifth_root.md` §2 / `fifth_root.tex` §3 `lem:boost`)

| Claim / Step | Audit Result | Edge Cases & Proof Verification |
|---|---|---|
| Containment of $D$ and $\supp \nu$ | **PASS** | $U$ is a regular dilation of $D = 2B_2^*$ at scale in $[\lambda/2, \lambda]$. Since $\psi(x) = \phi(2x) = \phi(x)^2$ for $\phi = 2^{-1}\psi$, $\|1 - \psi(x)\| \le 2\|1 - \phi(x)\|$, giving $D \subseteq (B_1^*)_{2\lambda}$ and $\supp \nu = U - U \subseteq D_{2\lambda} \subseteq D_{1/(400d)} \cap (B_1^*)_{4\lambda}$. Since $4\lambda < 10^{-8}/d \le 1/(100d)$, $u = \beta/\beta_0 \in [(1+10^{-6})^{-1}, 1]$. |
| Cross terms & $\beta(f*f)$ on $D \cup \supp \nu$ | **PASS** | For $z \in D \cup \supp\nu$ and $y \in B_1^*$, $z \pm y \in B_0^* = (B_1^*)_{1+10^{-8}/d}$, so $\mu_{A'} * \mu_{B_0^*} = \mu_{A'}^\circ * \mu_{B_0^*} = \mu_{B_0^*}^\circ * \mu_{A'} = 1/\beta_0$ and $\beta/\beta_0^2 \le \mu_{B_0^*}^\circ * \mu_{B_0^*} \le 1/\beta_0$. Hence $\langle \beta(f*f), \mu_C \rangle < 1/2 - u < -3/8$. With least even $p_0 \ge 2$ satisfying $\gamma^{-1/p_0} \le 3/2$ (so $p_0 = O(M)$), Hölder on $D$ gives $\|\beta(f*f)\|_{p_0, D} > 1/4$. |
| Pointwise bound $\mu_D \le 2\mu_{D_+} * \nu$ | **PASS** | For $z \in D$ and $w \in \supp\nu \subseteq D_{1/(400d)}$, $z - w \in D_+ = D_{1+1/(400d)}$. Regularity of $D = 2B_2^*$ gives $\|D_+\|/\|D\| \le 5/4 \le 2$, so $\mu_D(z) \le 2(\mu_{D_+} * \nu)(z)$ everywhere. |
| Fourier positivity & ALL moments $\ge 0$ | **PASS** | For real $f$, $\widehat{f*f}(\chi) = \widehat{f}(\chi)^2$ and $\widehat{g}(\chi) = \beta\|\widehat{f}(\chi)\|^2 \ge 0$, while $\widehat{\nu}(\psi) = \|\widehat{\mu_U}(\psi)\|^2 \ge 0$ (and $\overline{\widehat{\nu}(\psi)} = \widehat{\nu}(\psi)$). Expanding $\E_{w \sim \nu}(\beta(f*f)(x+w))^{p_0}$ in characters and applying the triangle inequality termwise gives $\le \E_\nu g^{p_0}$. Likewise, for **every** integer $m \ge 0$ (including all odd $m$), $\E_\nu g^m = \sum_{\chi_1,\dots,\chi_m} (\prod \widehat{g}(\chi_i))\widehat{\nu}(\chi_1\cdots\chi_m) \ge 0$ even though $g$ takes negative values on $G$. |
| Binomial & $L^{16p_0}$ lower bound (3) | **PASS** | $\|g\|_{p_0,\nu} \ge (2^{-1}4^{-p_0})^{1/p_0} \ge 1/8$. Dropping all nonnegative terms except $k=p_0$ in $\E_\nu(1+g)^{16p_0}$ gives $\binom{16p_0}{p_0} 8^{-p_0} \ge 16^{p_0} 8^{-p_0} = 2^{p_0}$. On $\supp\nu$, $1 + g - F \in [(1-u)^2, 1-u] \subseteq [0, 10^{-6}]$. Since $16p_0$ is even and $\nu$ is the law of $x - y$ on $U \times U$, $\|F(x-y)\|_{16p_0, U\times U} \ge 2^{1/16} - 10^{-6} > 1 + 1/32$ (since $(1+1/32+10^{-6})^{16} < 2$), and $0 \le F \le 1/a$. |
| Gram kernel representation | **PASS** | $v_x(t) = \sqrt{\beta}\mu_{A'}(t+x)$ gives $\langle v_x, v_y \rangle = \beta \E_t \mu_{A'}(t+y)\mu_{A'}(t+x) = F(x-y)$, and $T_w v_x = v_{x+w}$ is orthogonal on $L^2(G)$. |

**Verified in [`audit5_bohr_prep.py`](../checks/audit5_bohr_prep.py):**
- Exact rational inequalities $(1+1/32+10^{-6})^{16} < 2$, $\binom{16p_0}{p_0}8^{-p_0} \ge 2^{p_0}$ for $p_0 \in \{2,\dots,40\}$, and scale comparisons (`test_analytic_inequalities_sec2`).
- Exact rational convolution / Fourier moment test on $\Z/25\Z$ with non-symmetric $A'$ where $g$ takes negative values, confirming $\E_\nu g^m \ge 0$ for $m = 0,\dots,9$ (all odd & even), $\E_\nu(\beta(f*f)(x+\cdot))^{p_0} \le \E_\nu g^{p_0}$ for all $x$ and $p_0 \in \{2,4,6\}$, $1+g-F \in [(1-u)^2, 1-u]$, and an explicit counterexample on $\Z/5\Z$ where a non-Fourier-positive $\nu$ violates $\E_\nu g^1 \ge 0$ and $\E_\nu g^3 \ge 0$ (`exact_dft_conv_moments_test`).
- End-to-end trigger of Case (2b) and eq. (3) on the 3-AP-free set $A = \{0,1\}^3 \subset (\Z/3\Z)^3$ (`test_case_2b_end_to_end`).

---

## 4. Discrepancies Between `cycle5_fifth_root.md` and `fifth_root.tex`

No mathematical discrepancies were found between `cycle5_fifth_root.md` (§§1–2) and `fifth_root.tex` (§§2–3); all constants, bounds, and definitions match. Three minor expositional differences exist:
1. **Circle vs. parameter interval wording:** [`cycle5_fifth_root.md`](../supplement/cycle5_fifth_root.md) writes *"Partition this arc into at most 26 intervals of length at most $r/4$"*, whereas [`fifth_root.tex`](../paper/fifth_root.tex) more precisely partitions the parameter interval $[-\pi r, \pi r]$ (useful at $r=1$ where $[-\pi,\pi]$ wraps the full circle).
2. **Open-interval containment justification:** [`fifth_root.tex`](../paper/fifth_root.tex) writes *"since $2l \le 2/99 < \ln 2$, we still have $J_t \subseteq [-\ln 4, \ln 2]$"*. Because $t$ is an endpoint of $I_t$ of length $l$, points of $J_t$ lie at distance at most $\frac{3}{2}l < 2l \le 2/99 < \ln 2$ from $t$, so the containment holds with room to spare.
3. **Explicit recentering shift $x_0$:** [`cycle5_fifth_root.md`](../supplement/cycle5_fifth_root.md) writes *"Recenter and put $A' = A \cap B_1^*$"* (implicitly replacing $A$ by $A - x_0$), whereas [`fifth_root.tex`](../paper/fifth_root.tex) explicitly writes $x_0 \in B_{1+\lambda}$ and $A' = (A - x_0) \cap B_1^*$.
