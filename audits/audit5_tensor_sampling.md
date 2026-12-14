# Red-Team Audit 3 (`tensor-sampler`): Gram Tensor Concentration & Rare Empirical Sampling

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk).

**Scope:** Independent from-scratch audit of [cycle5_fifth_root.md](../supplement/cycle5_fifth_root.md) (§§4–5), [fifth_root.tex](../paper/fifth_root.tex) (§§5–6), and [Cycle5Tensor.lean](../lean/Cycle5Tensor.lean).  
**Verification script:** [audit5_tensor_sampling.py](../checks/audit5_tensor_sampling.py) (`python -B erdos142/audit5_tensor_sampling.py` passed, exit code 0, zero floating-point proof steps).  
**Verdict:** **PASS** — No mathematical gaps, broken constants, or failing edge cases found.

---

## 1. Gram Tensor Cauchy–Schwarz (§4 `.md` / §5 `.tex` / `Cycle5Tensor.lean`)

### 1.1 Verification of the Tensor Expectation Identity
For independent $x, x' \in E$ and independent $y \in E$, with $D = v_x - v_{x'}$ and $v_z(t) = \sqrt{\beta}\,\mu_{A'}(t+z)$:
$$
\mathbb{E}_{x,x',y \in E} |\langle D, v_{y-w}\rangle|^p
= \langle \mathbb{E}_{x,x' \in E} D^{\otimes p},\, \mathbb{E}_{y \in E} v_{y-w}^{\otimes p} \rangle
\le \bigl(\mathbb{E}_{x,x',y,y' \in E} \langle D, D'\rangle^p\bigr)^{1/2}
    \bigl(\mathbb{E}_{y,y' \in E} F(y-y')^p\bigr)^{1/2}.
$$
Every hypothesis required for this identity holds:
1. **Realness of the inner product:** $v_z$ is real-valued, so $\langle D, v_{y-w}\rangle \in \mathbb{R}$ and $\langle u^{\otimes p}, v^{\otimes p}\rangle = \langle u, v\rangle^p$ requires no complex conjugation.
2. **Evenness of $p$:** Lemma `lem:harmonic` selects $p$ as the largest even integer $\le \epsilon Q$ ($p \ge 64$). Evenness ensures $|\langle D, v_{y-w}\rangle|^p = \langle D, v_{y-w}\rangle^p$ without sign cancellation. In [audit5_tensor_sampling.py](../checks/audit5_tensor_sampling.py), an explicit odd-$p$ test ($n=7, A=\{0,1,3\}, E=\{0,1,4\}, p=3, w=1$) confirms $\mathbb{E}\langle D, v_{y-w}\rangle^3 = 0 < \mathbb{E}|\langle D, v_{y-w}\rangle|^3$.
3. **Independence:** $(x, x')$ is independent of $y$, allowing expectations to pass inside the bilinear inner product on $L^2(G)^{\otimes p} \cong L^2(G^p)$, and $(x,x'), (y,y')$ are independent pairs when expanding $\|\mathbb{E} D^{\otimes p}\|^2$.
4. **Isometric shift $T_w$:** $(T_w v_x)(t) = v_x(t+w) = v_{x+w}(t)$ is orthogonal on $L^2(G)$, so $v_{y-w} = T_{-w} v_y$ gives $\langle v_{y-w}, v_{y'-w}\rangle = \langle v_y, v_{y'}\rangle = F(y-y')$. (Note `.tex` L113 writes $\langle T_w^{\otimes p}\mathbb{E} D^{\otimes p}, \mathbb{E} v_y^{\otimes p}\rangle$, which agrees with L344 since $T_{-w}^* = T_w$.)

### 1.2 Why $\|\langle D, D'\rangle\|_p \le 20\epsilon\sigma$ Holds Without Joint Independence
Expanding $\langle D, D'\rangle$ and subtracting/adding $\sigma$ gives
$$
\langle D, D'\rangle = (F(x-y)-\sigma) - (F(x-y')-\sigma) - (F(x'-y)-\sigma) + (F(x'-y')-\sigma).
$$
The four pairs $(x,y), (x,y'), (x',y), (x',y')$ on $E^4$ are **not** mutually independent (they share coordinates). However, each coordinate pair has marginal distribution uniform on $E^2$, and Minkowski's triangle inequality in $L^p(E^4)$ requires no independence:
$$
\|\langle D, D'\rangle\|_{p, E^4} \le 4\|F - \sigma\|_{p, E^2} \le 4 \cdot 5\epsilon\sigma = 20\epsilon\sigma.
$$

### 1.3 Two-Step Replacement Constant & `.md` / `.tex` / `Cycle5Tensor.lean` Comparison
- Taking $p$-th roots after Cauchy–Schwarz gives the one-coordinate replacement bound $\|F(x-y+w) - F(x'-y+w)\|_{p, E^3} \le \sqrt{20\epsilon(1+\epsilon)}\,\sigma$ (since $\|F\|_{p, E^2} \le \|F\|_{Q, E^2} \le (1+\epsilon)\sigma$).
- Averaging over $x'$ by Jensen's inequality gives $\|F(x-y+w) - \mathbb{E}_{x'\in E} F(x'-y+w)\|_{p, E^2} \le \sqrt{20\epsilon(1+\epsilon)}\,\sigma$.
- Swapping $x \leftrightarrow y$ via $F(x'-y+w) = \langle v_{x'+w}, v_y\rangle = \langle T_w v_{x'}, v_y\rangle$ and averaging over $(x', y')$ by Jensen gives $\|\mathbb{E}_{x'\in E} F(x'-y+w) - H(w)\|_{p, E} \le \sqrt{20\epsilon(1+\epsilon)}\,\sigma$.
- By the $L^p(E^2)$ triangle inequality, $\|F(x-y+w) - H(w)\|_{p, E^2} \le 2\sqrt{20\epsilon(1+\epsilon)}\,\sigma$. At $\epsilon = 2^{-44}$, $4 \cdot 20 \epsilon(1+\epsilon) < 2^{-37} < 2^{-30}$, so $2\sqrt{20\epsilon(1+\epsilon)} < 2^{-15}$ with $>14\times$ margin.
- **`.md` vs `.tex`:** Both [cycle5_fifth_root.md](../supplement/cycle5_fifth_root.md) and [fifth_root.tex](../paper/fifth_root.tex) agree on $\sqrt{20\epsilon(1+\epsilon)}\,\sigma$ for one replacement and $2\sqrt{20\epsilon(1+\epsilon)}\,\sigma < 2^{-15}\sigma$ for the full two-step replacement.
- **`Cycle5Tensor.lean` inspection:** `lean` is not installed in this Windows environment, so `Cycle5Tensor.lean` was audited by full line-by-line inspection. `tensor_representation`, `moment_identity`, `tensor_cauchy`, and `difference_cauchy` are valid over arbitrary `[CommRing R]` / `[OrderedRing R]` for all `p : Nat`. Note that `difference_cauchy` bounds `(∑ (G(l x, y) - G(r x, y))^p)^2` for one-sided replacement without absolute values; the paper's even-$p$ choice is what identifies `(·)^p` with `|·|^p`, and the paper handles Minkowski on $E^4$ and the two-step Jensen/triangle argument separately (matching the exact scope stated in `.tex` L358–360 and `.md` L102).

### 1.4 Explicit Non-Gram Counterexamples (Necessity of the Gram Property)
Both counterexamples are verified in exact `Fraction` arithmetic in [audit5_tensor_sampling.py](../checks/audit5_tensor_sampling.py):
1. **Minimal counterexample ($\mathbb{Z}/7\mathbb{Z}$, $E=\{0,1\}$, $p=64$, $\sigma=1$):** $F_1 = [1, 1, 0, 1, 1, 0, 1]$ is symmetric, nonnegative, $F_1(0) = 1 \ge F_1(z)$, and identically $1$ on $E - E$ ($\|F_1 - 1\|_{64, E^2} = 0$). However, on $\{0, 1, 5, 6\}$ with $u = (1, -1, 1, -1)$, the quadratic form is $-4 < 0$ (non-Gram). At $w = 2$, $H(2) = 1/2$ and $\|F_1(x-y+2) - H(2)\|_{64, E^2} = 1/2 \gg 2^{-15}$, breaking (6) and `difference_cauchy` (LHS $> 0$, RHS $= 0$).
2. **Strictly positive, locally PSD counterexample ($\mathbb{Z}/21\mathbb{Z}$, $E_2=\{0,1,2,3,4\}$, $p=64$, $q_j=2^{50}$, $\epsilon=2^{-44}$, $\delta=2^{-52}$):** Define $F_2(0)=1$, $F_2(z)=1-\delta$ for $1 \le |z| \le 4$, and $F_2(z)=1/10$ for $|z| \ge 5$. Then $0 < F_2 \le F_2(0) = 1$, $F_2|_{E_2 \times E_2} = (1-\delta)J + \delta I$ is strictly positive definite, $\|F_2 - 1\|_{64, E_2^2} < \delta \ll 5\epsilon$, and $\mathbb{E}_{E_2^2}[F_2^{-q_j}] \le (1-\delta)^{-2^{50}} \le 4/3 < 4$ (by Bernoulli's inequality). Yet on $\{0, 4, 5, 9\}$ with $u = (1, -1, 1, -1)$, the quadratic form is $-9/5 + 6\delta < 0$ (non-Gram), and at $w = 5$ **both** (6) ($H(5) < 1/2$, $\|F_2(x-y+5) - H(5)\|_{64, E_2^2} > 2^{-15}$) and (7) ($H(5) \le (1 - 2^{-10})$, yet $J(5) = 2/5 \gg e^{-64}$) fail.

---

## 2. Rare One-Difference Empirical Sampling (§5 `.md` / §6 `.tex`)

### 2.1 Containment and Regularity of $W$ (Including $d=1$)
- $S$ is a regular dilation of $U$ at relative scale in $[1/(4000(d+1)), 1/(2000(d+1))]$, where $d = \operatorname{rank}(U) \ge 1$.
- By symmetry $-S = S$ and triangle inequality, $E + S \subseteq E + S - S \subseteq U_{1 + 1/(1000(d+1))} \subseteq U_{1 + 1/(400d)} = W$ since $1000(d+1) > 400d$ for all $d \ge 1$.
- At $d = 1$ (and all $d \ge 1$), $u = 1/(400d) \le 1/(100d)$ lies in the regularity range of $U$, giving $|E+S| \le |W| \le (1 + 100d \cdot \frac{1}{400d})|U| = \frac{5}{4}|U| < 2|U|$.

### 2.2 Bounds on $J(0)$, Eq. (7), $\ell$, and Markov Counts
- **$J(0)$:** $1 - J(0) \le (5\epsilon \cdot 2^{12})^p < (2^{-29})^{64} < 2^{-12}$.
- **Eq. (7):** If $H(w) \le (1 - 2^{-10})\sigma$, any $(x,y) \in E^2$ with $x - y + w \in P$ satisfies $|F(x-y+w) - H(w)| \ge (2^{-10} - 2^{-12})\sigma = 3 \cdot 2^{-12}\sigma$. Since $\sigma > 1 > 0$, Markov gives $J(w) \le (2^{-15}/(3 \cdot 2^{-12}))^p = 24^{-p} < e^{-p}$ for all $p \ge 64$ (and even $p \ge 1$).
- **Sample length $\ell$ and false-positive tail:** Since $|W| \ge |E| \ge 1$, $\frac{16}{p}\ln(128|W|/|E|) > 0$, so $\ell = \lceil \frac{16}{p}\ln(128|W|/|E|) \rceil \ge 1$. For any $x \in W$ with $f_1(x) < e^{-p/2}$, setting $k = \lceil \ell/2 \rceil \ge \ell/2$, a union bound over $\binom{\ell}{k} \le 2^\ell$ subsets gives
  $$
  \Pr_{\mathbf{y}}[f_{\mathbf{y}}(x) \ge 1/2] \le \binom{\ell}{k} e^{-pk/2} \le 2^\ell e^{-p\ell/4} \le e^{-p\ell/8}
  $$
  for every $\ell \ge 1$ and $p \ge 64 > 8\ln 2$ (verified explicitly for $\ell = 1$ as well). Since $e^{-p\ell/8} \le (|E|/(128|W|))^2$, expected false positives in $W$ are at most $|W|(|E|/(128|W|))^2 = \frac{|E|^2}{128^2 |W|} \le \frac{|E|}{128^2} < \frac{|E|}{128}$.
- **Expected low empirical points and simultaneous Markov bound:** $\mathbb{E}_{\mathbf{y}}[|\{x \in E : f_{\mathbf{y}}(x) < 1/2\}| / |E|] \le 2(1 - J(0)) \le 2 \cdot 2^{-12} = 2^{-11}$. By Markov at threshold $|E|/16$:
  - $\Pr(\text{FP in } W > |E|/16) \le \frac{1/128}{1/16} = \frac{1}{8}$,
  - $\Pr(\text{low points in } E > |E|/16) \le \frac{2 \cdot 2^{-12}}{1/16} = \frac{32}{2^{12}} = \frac{1}{128}$.
  Hence a tuple $\mathbf{y} \in E^\ell$ is good with probability $> 1 - \frac{1}{8} - \frac{1}{128} = \frac{111}{128} > \frac{1}{2}$. Even if $|E| < 16$ (including $|E|=1$ with huge $|W|/|E|$), the integer count bounds $\le |E|/16$ simply force $0$ false positives and $0$ low points, and Markov still holds verbatim.

### 2.3 Double Counting, Eq. (8), and Eq. (9)
- Mapping good pairs $(\mathbf{y}, t) \in E^\ell \times S$ to $\mathbf{z} = \mathbf{y} + (t,\dots,t) \in (E+S)^\ell$ uniquely determines $\mathbf{y}$ from $(\mathbf{z}, t)$, giving a nonempty $Y \subseteq S$ (since $|E| \ge 1$ and $0 \in S$) with $|Y| \ge \frac{1}{2} |E|^\ell |S| / |E+S|^\ell$.
- Using $\ell = \lceil x \rceil \le 1 + x$ and $|E+S| \le |W| \le 2|U|$,
  $$
  h_Y = \ln\frac{|S|}{|Y|} \le \ln 2 + \left(1 + \frac{16}{p}(h + 8\ln 2)\right)(h + \ln 2)
  \le 2(1+h) + \frac{64}{p}(1+h)^2 \ll 1 + h + \frac{(1+h)^2}{p}.
  $$
  The ceiling $+1$ term is required when $\ell = 1$ (e.g., $h = 0, p = 256$), and is cleanly absorbed into $1 + h$.
- For $t, t' \in Y$, substitution gives $f_{\mathbf{z}-t}(x) = f_{\mathbf{z}-t'}(x + t - t')$. Since $x \mapsto x + t - t'$ is injective on $E$ and maps $E$ into $E + S - S \subseteq W$, removing at most $|E|/16$ low points for $\mathbf{z} - t$ and at most $|E|/16$ inverse images of false positives for $\mathbf{z} - t'$ leaves at least $\frac{7}{8}|E|$ points $x \in E$ with $f_1(x + t - t') \ge e^{-p/2}$. Hence $J(t - t') \ge \frac{7}{8} e^{-p/2} > e^{-p}$ (for $p \ge 64 > 2\ln(8/7)$), forcing $H(t - t') > (1 - 2^{-10})\sigma$ by (7).

---

## 3. `.md` vs `.tex` Cross-Check Notes (Non-Breaking Expositional Differences Only)

1. **Section numbering:** `.md` §§4–5 correspond to `.tex` §§5–6 (because `.tex` §1 is the Introduction).
2. **Overview notation:** `.tex` L117 writes $O(1 + h + h^2/p)$ informally in the overview, whereas Lemma `lem:sampling` (L367) and Theorem `thm:main` (L507) use the exact $O(1 + h + (1+h)^2/p)$. (When $h < 1$, $(1+h)^2/p \le 4/p < 1$ is absorbed in $O(1)$.)
3. **Explicitness:** `.tex` spells out $k = \lceil \ell/2\rceil$, $24^{-p} < e^{-p}$, $1 - 1/8 - 1/128 > 1/2$, and the $\ell \le 1 + \frac{16}{p}\ln\frac{256|U|}{|E|}$ ceiling step explicitly; `.md` states the condensed inequalities. All constants match.

---

## 4. Verification Output (`python -B erdos142/audit5_tensor_sampling.py`)

```
PASS: Exact scalar constants, margins, and regularity bounds (zero floats)
PASS: Gram tensor exact rational identities (42 group/shift checks) + odd-p cancellation
PASS: Non-Gram counterexamples break both (6) and (7) while satisfying all non-Gram hypotheses
PASS: Section 5/6 sampling combinatorics (l=1, l=2 exhaustive, binomial tails, tiny |E|, Bohr d=2)
ALL AUDIT5 TENSOR & SAMPLING CHECKS PASSED
```
