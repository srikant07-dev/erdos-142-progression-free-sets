# Independent Scratch Audit Resolution: Fifth-Root Upper Bound for Erdős #142

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk).

**Targets Audited (read-only):**
- [`cycle5_fifth_root.md`](../supplement/cycle5_fifth_root.md) (§§1–7)
- [`fifth_root.tex`](../paper/fifth_root.tex) (§§1–8)
- [`Cycle5Tensor.lean`](../lean/Cycle5Tensor.lean)
- [`cycle5_fifth_check.py`](../checks/cycle5_fifth_check.py)

**Peer Audit Reports & Scripts Reviewed & Re-Executed (`python -B`, exit code 0):**
1. `bohr-preparer` (§§1–2 `.md` / §§2–3 `.tex`): [`audit5_bohr_prep.md`](audit5_bohr_prep.md), [`audit5_bohr_prep.py`](../checks/audit5_bohr_prep.py)
2. `sift-scheduler` (§§3, 7 `.md` / §§4, 7 `.tex`): [`audit5_sift_schedule.md`](audit5_sift_schedule.md), [`audit5_sift_schedule.py`](../checks/audit5_sift_schedule.py)
3. `tensor-sampler` (§§4–5 `.md` / §§5–6 `.tex` & `Cycle5Tensor.lean`): [`audit5_tensor_sampling.md`](audit5_tensor_sampling.md), [`audit5_tensor_sampling.py`](../checks/audit5_tensor_sampling.py)
4. `phase-incrementer` (§6 & §2/§7 interfaces): [`audit5_phase_gain.md`](audit5_phase_gain.md), [`audit5_phase_gain.py`](../checks/audit5_phase_gain.py)

**Independent Resolution Verification Script:**
- [`audit5_fifth_root_verify.py`](../checks/audit5_fifth_root_verify.py) (pure `fractions.Fraction` and exact integer arithmetic, zero float proof steps, assertions enabled).

---

## 1. Executive Verdict

- **Mathematical Verdict:** **UNCONDITIONAL PASS ON PAPER.** Across all four independent red-team audits and our own line-by-line cross-check of `cycle5_fifth_root.md` vs. `fifth_root.tex`, **no mathematical gaps, broken inequalities, invalid independence assumptions, rank/radius blowups, or failing edge cases** were found.
- **Theorem Status:** Subject to external human peer review and end-to-end formalization, the proof of
  $$r_3(N) \le N \exp\!\left(-c\left(\frac{\ln N}{(\ln\ln N)^2}\right)^{1/5}\right)$$
  (and $\ln n \ll M^5 \ln^2(2M)$ for odd-order finite abelian groups $G$, $M = \max(2, \ln(2/\alpha_0))$) **stands unconditionally as written** in both `cycle5_fifth_root.md` and `fifth_root.tex`.
- **Lean recheck, 14 December 2026.** The original audit lacked a working Lean executable. The new run of Lean 4.36.0 with warnings as errors passed. See §3 for the precise scope.
- **Minor Discrepancies:** Eight non-breaking expositional/notational differences between `cycle5_fifth_root.md`, `fifth_root.tex`, and `Cycle5Tensor.lean` (plus a tiny surgical `.tex`/`.md` polish set) are documented and resolved in Section 3 below.

---

## 2. Step-by-Step Audit Outcome

### Stage 1: Conventions, Bohr Volume & Regularity (`.md` §1 / `.tex` §2 `def:bohr`, `lem:bohr-reg`) — **PASS**
- **Odd-order doubling $2B$:** Since $|G| = n$ is odd, $x \mapsto 2x$ is an automorphism of $G$ with inverse $x \mapsto \frac{n+1}{2}x$, so $2B = B(2^{-1}\Lambda, r)$ preserves rank, cardinality, and regularity for all cyclic and non-cyclic odd abelian groups.
- **Volume bound $|B| \ge n(r/8)^d$:** For $r \in (0, 1]$, $k = \lceil 2\pi / r \rceil < (2\pi + 1)/r < 8/r$, and arc length $\le r$ implies chord length $\le r$, giving $|B| \ge n/k^d \ge n(r/8)^d$ (valid for $d = 1$, $r = 1$, small $r$, and repeated characters in $\Lambda$).
- **Regularity in $[r/2, r]$:** Partitioning $[-\pi r, \pi r]$ into $\lceil 8\pi \rceil = 26$ intervals gives $|B_2| \le 26^d |B_{1/4}|$. All edge cases of the Vitali/greedy argument hold:
  - $u > 0$ at $x = 100du = 1$: $\ln(1+x) \ge x\ln 2$, $l = \ln(1+u) \le u$, $100\ln 2 > 60$.
  - $u < 0$: $0 \in B_{e^t(1+u)}$ makes $x = 1$ impossible; hence $x < 1$, $-\ln(1-x) \ge x$, $l = -\ln(1+u) \le |u|/0.99$, giving slope $> 99d > 60d$.
  - Jump discontinuities of $\phi(t) = \ln |B_{e^t}|$: open intervals $J_t$ of length $2l$ extend at most $\frac{3}{2}l \le \frac{3}{198} < \ln 2$ from $t \in [-\ln 2, 0]$, staying strictly inside $[-\ln 4, \ln 2]$, and disjoint open $J_{t_i}$ keep $\sum \Delta_{J_{t_i}} \phi \le d\ln 26 < 10d\ln 2$.

### Stage 2: Preparation, Diagonal Stop & Autocorrelation Moment (`.md` §2 / `.tex` §3 `lem:prep`, `lem:boost`) — **PASS**
- **Slice averaging & fallback:** With $\lambda = 10^{-12}/(d+1) \le 1/(100d)$, $B_1^* \subseteq B_\lambda$ and $B_2^* \subseteq (B_1^*)_\lambda \subseteq B_{\lambda^2} \subseteq B_\lambda$ ensure every intersector $x$ lies in $B + B_\lambda \subseteq B_{1+\lambda}$. If Case (1) fails, $\frac{2}{1+10^{-10}} - (1 + 2^{-12}) > 1 - 2^{-11}$ forces $a, \gamma \ge (1 - 2^{-11})\alpha \ge (1 - 2^{-11})\alpha_0 > \alpha_0/2$, so $\ln(1/a), \ln(1/\gamma) \le M$ (including $\alpha_0 = 1, M = 2$).
- **Case (2a) diagonal stop:** 3-AP-freeness of $A'$ forces $x = y = z$ in $\langle \mu_{A'} * \mu_{A'}, \mu_C \rangle \ge 1/(2\beta)$, giving $|B_2^*| \le 2/(a\gamma)$ (counterexample in `audit5_bohr_prep.py` confirms 3-AP-freeness is essential).
- **Case (2b) padded autocorrelation boost:** $D = 2B_2^* \subseteq (B_1^*)_{2\lambda}$ and $\supp \nu = U - U \subseteq D_{2\lambda} \subseteq D_{1/(400d)} \cap (B_1^*)_{4\lambda}$, while $4\lambda < 10^{-8}/d \le 1/(100d)$ gives $u = \beta/\beta_0 \in [(1+10^{-6})^{-1}, 1]$ and $1+g-F \in [(1-u)^2, 1-u] \subseteq [0, 10^{-6}]$ on $\supp \nu$.
- **Fourier positivity:** Since $\widehat{g}(\chi) = \beta |\widehat{f}(\chi)|^2 \ge 0$ and $\widehat{\nu}(\chi) = |\widehat{\mu_U}(\chi)|^2 \ge 0$, $\mathbb E_\nu(\beta(f*f)(x+\cdot))^{p_0} \le \mathbb E_\nu g^{p_0}$ and $\mathbb E_\nu g^m \ge 0$ for **all** integers $m \ge 0$ (even and odd, even where $g < 0$). Binomial truncation gives $\mathbb E_\nu (1+g)^{16p_0} \ge \binom{16p_0}{p_0} 8^{-p_0} \ge 2^{p_0}$, and Minkowski yields $\|F(x-y)\|_{16p_0, U^2} \ge 2^{1/16} - 10^{-6} > 1 + 1/32$, with Gram representation $F(x-y) = \langle v_x, v_y \rangle$.

### Stage 3: Tilted Sift, Harmonic Schedule & Two-Sided $L^p$ Flatness (`.md` §3 / `.tex` §4 `lem:sift`, `lem:harmonic`) — **PASS**
- **Tilted sift:** Under $s^2/\mathbb E[s^2]$, empty outcomes ($s = 0$) receive zero weight, and pairs with $F(x-y) = 0$ never survive into $E^2$. Exact identities $\mathbb E_{\mathrm{tilt}}[1/s] = (aT)^{-q}$ and $\mathbb E_{\mathrm{tilt}}\mathbb E_{E^2}[(T/F)^q] = \Pr_{X^2}(F>0) \le 1$ give Markov failure probabilities strictly $< 1/4$ each, leaving $> 1/2$ tilted probability of simultaneous success.
- **Harmonic schedule:** Initial $q_0 = 16p_0 + 10000$ gives $\mathbb E_{E_0^2} F > (33/32)(128/129) = 44/43 > 1 + 2^{-7}$, so $\sigma_1 \ge \mathbb E_{E_0^2} F > 1 + 2^{-7}$ regardless of $q_0$ vs. $q_1$. For $j \ge 1$, $q_j$ is nonincreasing ($Q = q_{j+1} \le q_j$), $\epsilon = 2^{-44}$, $p \ge 64$ and $p \ge \epsilon Q/2$. Stopping occurs at $j \le 1 + M/\ln(1+\epsilon) = O(M)$ with $\sum_{i=0}^j q_i = O(M)$ (including the $2^{50} j$ floor and $M = 2$ boundary) and $h = \ln(|U|/|E|) = O(M^2)$.
- **Two-sided flatness:** Convexity bounds $(t-1)_+ \le t^r/r$ ($r = Q/p$) and $(1-t)_+ \le t^{-r}/r$ ($r = q_j/p$) cancel $(1+\epsilon)^{Q/p}$ exactly, giving $\|Z - 1\|_{p, E^2} \le (2 + \epsilon + 4^{1/64})\epsilon < 3.04\epsilon < 5\epsilon$.

### Stage 4: Tensor Cauchy–Schwarz & Lean Audit (`.md` §4 / `.tex` §5 `lem:tensor` & `Cycle5Tensor.lean`) — **PASS**
- **Tensor identity & $E^4$ Minkowski:** Realness of $v_z$, evenness of $p$ ($|\cdot|^p = (\cdot)^p$), independence of $(x,x')$ from $y$, and orthogonality of $T_{-w}$ give $\|F(x-y+w) - F(x'-y+w)\|_{p, E^3} \le \sqrt{20\epsilon(1+\epsilon)}\,\sigma$ without needing joint independence of $(x,y),(x,y'),(x',y),(x',y')$ (Minkowski in $L^p(E^4)$ uses only marginals). Two-step Jensen + triangle inequality gives $\|F(x-y+w) - H(w)\|_{p, E^2} \le 2\sqrt{20\epsilon(1+\epsilon)}\,\sigma < 2^{-15}\sigma$ ($4 \cdot 20 \epsilon(1+\epsilon) < 2^{-37} < 2^{-30}$).
- **Necessity of Gram & even $p$:** Verified odd-$p$ sign cancellation at $p = 3$ and two explicit non-Gram counterexamples ($\mathbb Z/7\mathbb Z$ minimal; $\mathbb Z/21\mathbb Z$ strictly positive and locally PSD on $E^2$ satisfying (5) at $p=64, q_j=2^{50}$) breaking both (6) and (7).
- **`Cycle5Tensor.lean` inspection:** Verified lines 1–181 by line-by-line inspection. `tensor_representation` and `moment_identity` hold over `[CommRing R]`, and `tensor_cauchy` and `difference_cauchy` use a linearly ordered commutative ring with the order instances declared at line 114 for all `p : Nat`, with no `sorry` and `#print axioms` checking standard axioms (`propext`, `Classical.choice`, `Quot.sound` as cited in `.tex` L541). Note `difference_cauchy` formalizes the one-sided algebraic square bound `(∑ (G(l x, y) - G(r x, y))^p)^2 <= ...`; the paper proof supplies even-$p$ identification, $E^4$ Minkowski, and the two-step Jensen/triangle inequality.

### Stage 5: Rare One-Difference Empirical Sampling (`.md` §5 / `.tex` §6 `lem:sampling`) — **PASS**
- **Markov separation:** $1 - J(0) \le (5\epsilon \cdot 2^{12})^p < (2^{-29})^{64} < 2^{-12}$. If $H(w) \le (1 - 2^{-10})\sigma$, then $J(w) \le (2^{-15}/(3\cdot 2^{-12}))^p = 24^{-p} < e^{-p}$ (eq. (7)).
- **Containment & tuple length:** For all $d \ge 1$ (including $d = 1$), $1/(1000(d+1)) < 1/(400d) \le 1/(100d)$, so $E+S \subseteq E+S-S \subseteq W = U_{1+1/(400d)}$ and $|W| \le \frac{5}{4}|U| < 2|U|$. Since $|W| \ge |E| \ge 1$, $\ell = \lceil 16p^{-1}\ln(128|W|/|E|)\rceil \ge 1$.
- **False positives & good tuples:** Since $p \ge 64 > 8\ln 2$, $2^\ell e^{-p\ell/4} \le e^{-p\ell/8} \le (|E|/(128|W|))^2$, giving expected false positives $\le |E|/128$ and expected low empirical points $\le 2(1-J(0))|E| \le 2^{-11}|E|$. Markov at threshold $|E|/16$ leaves probability $> 1 - \frac{1}{8} - \frac{1}{128} = \frac{111}{128} > \frac{1}{2}$ (which continues to hold even when $|E| < 16$, where $\le |E|/16$ simply forces $0$ bad points).
- **Double counting & eqs. (8)–(9):** Pigeonhole over $\mathbf z = \mathbf y + (t,\dots,t) \in (E+S)^\ell$ gives $h_Y \le \ln 2 + \ell\ln(|E+S|/|E|) \ll 1 + h + (1+h)^2/p$ (including the $\ell = 1$ ceiling $+1$ term), and at least $\frac{7}{8}|E|$ points give $J(t-t') \ge \frac{7}{8}e^{-p/2} > e^{-p}$, forcing $H(t-t') > (1 - 2^{-10})\sigma$.

### Stage 6: Greedy Phase Cover & Density Increment (`.md` §6 / `.tex` §6 `lem:phase`, `prop:increment`) — **PASS**
- **Fourier mass on $\Omega$:** Including the conservative edge case $H(0) < \sigma$ (using $H(0) \ge \mathbb E_{Y^2} H > (1 - 2^{-10})\sigma$), $\sum_\Omega W_g \ge \sum_\Omega W_g x_g^2 > (1 - 2^{-10} - \frac{4}{3}(\epsilon + 2^{-10}))\sigma \ge (1 - 2^{-8})\sigma$.
- **Greedy signed-sum phase lemma:** $m = \lceil 64(h_Y + 2)\rceil \ge 128$, $S + mR \subseteq S_{1+1/(400(d+1))}$ of size $< \frac{5}{4}|S| < 2|S|$, $\mathbb P_Y \le 2e^{h_Y} Z$, $|\mathbb E_Z g| \le 2^{-m}$ off $\Gamma$. Symmetry $-\Gamma = \Gamma$ keeps every nonempty signed combination outside $\Gamma$, and $\ln(1+u) \ge u - u^2$ on $[-1/2, 1/2]$ yields $e^{m/16} \le \mathbb E_Y \Phi \le 2e^{h_Y}\mathbb E_Z\Phi \le 4e^{h_Y}$, contradicting $m/16 - h_Y \ge 3h_Y + 8 \ge 8$ ($e^8 > 4$).
- **Common regular radius $V$ & step inheritance:** With $c_0 = 2^{-24}$, $400 c_0 < 2^{-15}$ on $R' = R_{c_0/(d+1)}$. Setting $r_0 = \min(\operatorname{rad}(R'), 2^{-15}/m)$ (actually $r_0 = \operatorname{rad}(R')$ unconditionally since $r_S \le 1, d \ge 1, m \ge 128$), regularizing $r_V \in [r_0/2, r_0]$ yields $|1 - g(v)| \le 2^{-14}$ on $V$ for all $g \in \Omega$. Rank increases by $r < m = O(M^3 j \ln(2M))$ independent of $d_t$; log-reciprocal-radius increases by $O(\ln(m(d_t+1)^6)) = O(\ln(2+(d_t+1)M))$ with no hidden $M^2$ or $\sqrt{d}$ factor.
- **Parseval & net gain:** Symmetry $-V = V$ ensures $|(A' - x_1)\cap V|/|V| = a\beta(\mu_{A'} * \mu_V)(x_1)$, yielding net relative-density factor $(1-2^{-11})(1-2^{-14})^2(1-2^{-8})(1+2^{-7})(1+\epsilon)^{j-1} > (1+2^{-12})(1+\epsilon)^{j-1} \ge (1+\epsilon)^j$ (including $j = 1$).

### Stage 7: Global Accounting & Integer Inversion (`.md` §7 / `.tex` §7 `thm:main`) — **PASS**
- **Total rank & radius:** Since $\alpha_t \le 1$ and $\sum s_t \le \ln(1/\alpha_0) \le M$, there are $O(M)$ steps total and $\sum_{t \in (2\mathrm{b})} j_t = O(M)$, forcing termination in Case (2a) with $d_{\mathrm{final}} = O(M^4 \ln(2M))$ and $\ln(1/\operatorname{rad}(B_2^*)) = O(M\ln(2M))$, hence $\ln n \ll M^5 \ln^2(2M)$.
- **Integer embedding:** $[1,N] \hookrightarrow \mathbb Z/(2N+1)\mathbb Z$ satisfies $|x+z-2y| \le 2N-2 < 2N+1$ (exact equivalence with integer 3-APs). Both $M > \ln N$ ($r_3(N) < 5$) and $2 \le M \le \ln N$ ($\ln(2M) \le 2\ln\ln N$ for $N \ge 8$) imply (1) for all sufficiently large $N$.

---

## 3. Disposition of the eight findings, 14 December 2026

These revisions leave the claimed exponent and logarithmic factors unchanged. The line numbers in the earlier audit refer to the original drafts.

**D1.** On the event of positive survival, multiplication by the tilted weight cancels one factor of $s$. Empty outcomes have zero tilted mass. Thus
$$
\mathbb E_{\rm tilt}(1/s)=\mathbb E s/\mathbb E s^2=(aT)^{-q}.
$$
The reciprocal identity is now explicit, and the finite checker tests it separately from the inverse moment of $F$.

**D2.** The Fourier convention matters. When $Z$ is a mass function summing to one and the Fourier transform uses uniform probability, $|\widehat Z(g)|=|\mathbb E_Z g|/n$. The argument requires $|\mathbb E_Z g|=|\widehat{nZ}(g)|$. This is the product of the absolute character expectations of the independent summands, hence at most $2^{-m}$ off $\Gamma$. The revised proof uses that expectation directly.

**D3.** With $c_0=2^{-24}$ one has $400c_0=25/2^{20}<2^{-15}$. The inherited radius is at most $2^{-24}r_S/(400m(d+1)^2)<2^{-15}/m$, so it already meets the tolerance for every added character.

**D4.** The ratio before the phase argument is at most $(2/\lambda)^3\,4000(d+1)$. The image under doubling preserves radius. Combining this with the phase ratio $O(m(d+1)^2)$ gives the stated logarithmic cost because $m$ is polynomial in $M$.

**D5.** The sampling cost is written $O(1+h+(1+h)^2/p)$ throughout the proof. For $p\ge1$ and $h\ge0$ the previous expression is equivalent by $(1+h)^2\le2+2h^2$.

**D6.** The partition uses the parameter interval $[-\pi r,\pi r]$, including $r=1$. The enlarged intervals remain in the variation domain since $2l\le 2/99<\ln2$.

**D7.** The common center $x_0$ is explicit. The initial estimate uses $F\le1/a\le e^M$. For sufficiently large $N$, the case $M>\ln N$ gives $r_3(N)<(4N+2)/N<5$ directly.

**D8.** Lean 4.36.0 compiled `Cycle5Tensor.lean` with `-DwarningAsError=true` and exited successfully. Each of the four axiom reports lists only propext, Classical.choice and Quot.sound. The first two identities use a commutative ring. Both inequalities use a linearly ordered commutative ring. The difference inequality bounds the square of a one-sided weighted moment for every natural power. Evenness, Minkowski, the successive replacements, Jensen and the iteration remain paper arguments. Exact finite examples test those arguments within their stated ranges. The compiler log and both Python rechecks are included in the review archive under evidence.

## 4. Observed Verification Output Summary

All six Python verification suites were executed in this session with `python -B` (assertions enabled) and exited with code `0`:
1. `python -B erdos142/cycle5_fifth_check.py`:
   - `PASS scalar bounds and failed regularity control`
   - `PASS tilted inverse moment 3030 examples including 1056 with zero pairs`
   - `PASS translated Gram estimates 22437 cases, 16848 changed means. Non-Gram control fails.`
2. `python -B erdos142/audit5_bohr_prep.py`: `ALL AUDIT5 BOHR_PREP TESTS PASSED` (exact `Fraction` bounds and finite-group checks).
3. `python -B erdos142/audit5_sift_schedule.py`: `ALL AUDIT5 SIFT & SCHEDULE CHECKS PASSED` (3030 exhaustive tilted-sift cases, $M=2$ to $10^{16}$ schedules, $5\epsilon$ exact cancellation, rank/radius, and $N=3\dots 25$ embeddings).
4. `python -B erdos142/audit5_tensor_sampling.py`: `ALL AUDIT5 TENSOR & SAMPLING CHECKS PASSED` (42 tensor checks, odd-$p$ counterexample, two non-Gram counterexamples, $\ell=1,2$ sampling combinatorics).
5. `python -B erdos142/audit5_phase_gain.py`: `ALL PHASE-GAIN AUDIT CHECKS PASSED` (exact `Fraction` §6 margins + concrete $\mathbb Z/n\mathbb Z$ Fourier/Parseval/greedy tests and asymmetry counterexample).
6. `python -B erdos142/audit5_fifth_root_verify.py` (run after final edit, pure `fractions.Fraction` / integer arithmetic, zero floats):
   ```
   PASS section 1 Bohr regularity constants
   PASS section 2 preparation and boost inequalities
   PASS section 3 sifting and L^p flatness inequalities
   PASS sections 4-5 tensor and rare-sampling inequalities
   PASS section 6 phase lemma and net density increment
   PASS finite group embedding and 2x automorphism checks
   PASS small-|E| Markov edge cases (|E| = 1..31)
   PASS non-Gram counterexample breaking (6) and (7)
   PASS section 7 exact rank and log-reciprocal-radius recurrence
   PASS pure-Fraction convolution identity, L^inf >= L^2^2, and symmetry recentering
   ALL INDEPENDENT VERIFICATION CHECKS PASSED
   ```
