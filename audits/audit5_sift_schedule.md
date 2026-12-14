# Red-Team Audit 2 (`sift-scheduler`): Tilted Sift, Harmonic Schedule, Two-Sided $L^p$ Flatness, and Global Accounting

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk).

**Scope:** Independent scratch verification of [cycle5_fifth_root.md](../supplement/cycle5_fifth_root.md) (§§3, 7) and [fifth_root.tex](../paper/fifth_root.tex) (§§4, 7), compared against the alternative schedule in [cycle5_tensor_review.md](cycle5_tensor_review.md). Exact rational and combinatorial checks are implemented in [audit5_sift_schedule.py](../checks/audit5_sift_schedule.py).

**Verdict:** **PASS (no mathematical breaks found).** Every inequality, edge case ($M=2$, $j=1$, zero pairs $F(x-y)=0$, empty outcomes $s=0$, radius loss accumulation at rank $M^4 \ln(2M)$, and integer inversion), and asymptotic bound holds rigorously. A few minor presentational discrepancies and implicit steps between `.md`, `.tex`, and `cycle5_tensor_review.md` are recorded below.

---

## 1. Tilted Sift (§3 in `.md`, §4 `lem:sift` in `.tex`)

- **Survival moments:** For $X \subseteq U$ nonempty, integer $q \ge 1$, $T = \|F(x-y)\|_{q, X\times X} > 0$, and $q$ independent uniform translates $t_1,\dots,t_q \in G$:
  - Fixed $x \in X$ survives one translate with probability $|A'|/n = a\beta$, so $\mathbb{E}[s] = (a\beta)^q$.
  - Fixed $(x,y) \in X^2$ (including diagonal $x=y$, where $F(0) = 1/a$ gives $a^2\beta F(0) = a\beta$) survives one translate with probability $\mathbb{E}_t[1_{A'}(x-t)1_{A'}(y-t)] = a^2\beta F(x-y)$, so $\mathbb{E}[s^2] = (a^2\beta T)^q > 0$.
- **Exact equality vs. inequality for $\mathbb{E}_{\mathrm{tilt}}[1/s]$:**
  - Under the tilted probability measure $d\mathbb{P}_{\mathrm{tilt}} = (s^2/\mathbb{E}[s^2])\,d\mathbb{P}$, outcomes with $E = \emptyset$ ($s = 0$) receive **zero** weight, and $\mathbb{E}[s^2] > 0$ guarantees $\{s > 0\}$ is nonempty.
  - On $\{s > 0\}$, $1/s$ is finite and $\mathbb{E}_{\mathrm{tilt}}[1/s] = \sum_{s>0} \mathbb{P}(\omega)\frac{s(\omega)^2}{\mathbb{E}[s^2]}\frac{1}{s(\omega)} = \frac{\mathbb{E}[s]}{\mathbb{E}[s^2]} = (aT)^{-q}$ holds as an **exact equality**.
  - *Discrepancy:* [cycle5_fifth_root.md](../supplement/cycle5_fifth_root.md) writes $\le (aT)^{-q}$, whereas [fifth_root.tex](../paper/fifth_root.tex) and [cycle5_tensor_review.md](cycle5_tensor_review.md) state the exact equality $= (aT)^{-q}$. Both are valid.
- **Zero pairs and no division by zero:** Whenever $(x,y) \in E^2$ for an outcome with $s > 0$, $x - t_1 \in A'$ and $y - t_1 \in A'$, so $F(x-y) \ge \frac{1}{a^2\beta n} > 0$. Zero pairs $F(x-y) = 0$ in $X^2$ can never survive into $E^2$, so $(T/F(x-y))^q$ is well-defined everywhere on $\operatorname{supp}(\mathbb{P}_{\mathrm{tilt}})$, and cancelling $(a^2\beta F(x-y))^q$ gives $\mathbb{E}_{\mathrm{tilt}}\mathbb{E}_{E^2}[(T/F)^q] = \Pr_{X^2}(F > 0) \le 1$ (strictly $< 1$ whenever $X^2$ contains zero pairs).
- **Simultaneous Markov bound:** On $\operatorname{supp}(\mathbb{P}_{\mathrm{tilt}})$, both $1/s \ge 1 > 0$ and $\mathbb{E}_{E^2}[(T/F)^q] \ge (aT)^q > 0$ are strictly positive, so each Markov failure probability is **strictly** $< 1/4$. Thus $|E|/|X| \ge (aT)^q/4$ and $\mathbb{E}_{E^2}[(T/F)^q] \le 4$ hold simultaneously with $\mathbb{P}_{\mathrm{tilt}}$-probability $> 1/2$, forcing $E$ nonempty and $\mathbb{E}_{E^2}[F] \ge 4^{-1/q}T$ by Jensen.

---

## 2. Harmonic Schedule & Stopping (§3 in `.md`, §4 `lem:harmonic` in `.tex`)

- **Initial sift ($q_0 = 16p_0 + 10000$):** Since $p_0 \ge 2$ is even with $\gamma^{-1/p_0} \le 3/2$ and $\ln(1/\gamma) \le M$, we have $p_0 = O(M)$ and $q_0 \ge 10032$. By Lemma `lem:boost` (`eq:F-init`), $T_0 = \|F\|_{q_0, U^2} \ge \|F\|_{16p_0, U^2} \ge 2^{1/16} - 10^{-6} > 33/32$. Since $4^{-1/q_0} \ge 4^{-1/10000} > 128/129$ (verified: $129^{10000} > 4 \cdot 128^{10000}$), $\mathbb{E}_{E_0^2}[F] > \frac{33}{32}\cdot\frac{128}{129} = \frac{44}{43} > 1 + 2^{-7}$.
- **$j = 1$ boundary:** Because $q_1 \ge 2^{50} \ge 1$ and $F \ge 0$, $\sigma_1 = \|F\|_{q_1, E_0^2} \ge \|F\|_{1, E_0^2} = \mathbb{E}_{E_0^2}[F] > 1 + 2^{-7}$ holds regardless of whether $q_1 \le q_0$ or $q_1 > q_0$.
- **Small $M$ ($M = 2$) & general $M \ge 2$:**
  - For $M = 2$, $M/(j\ln(2M)) = 2/(j\ln 4) < 2^{50}$ for all $j \ge 1$, so $q_j = 2^{50}$ for all $j \ge 1$, $Q = q_{j+1} = 2^{50} \le q_j$, and $p = 64 = \epsilon Q \ge \epsilon Q/2$.
  - For all $M \ge 2$ and $j \ge 1$, $j \mapsto M/(j\ln(2M))$ is strictly decreasing, so $Q = q_{j+1} \le q_j$. Moreover $Q \ge 2^{50}$ and $\epsilon = 2^{-44}$ give $\epsilon Q \ge 64$, so the largest even $p \le \epsilon Q$ satisfies $p \ge 64$ and $p > \epsilon Q - 2 \ge \epsilon Q/2$.
- **Stopping & harmonic sum:** Since $\sigma_k \ge (1+2^{-7})(1+\epsilon)^{k-1}$ at every reached stage $k \ge 1$ and $\sigma_k \le \max F \le 1/a \le 2/\alpha_0 \le e^M$, the loop stops at some $j \le 1 + M/\ln(1+\epsilon) = O(M)$ (constant $\approx 2^{45}$). For the sum:
  $$\sum_{i=1}^j q_i \le (2^{50}+2)j + \frac{M}{\ln(2M)}\sum_{i=1}^j \frac{1}{i} \le (2^{50}+2)(1+2^{45}M) + \frac{M(1+\ln j)}{\ln(2M)} = O(M).$$
  The $2^{50} j$ floor term stays $O(M)$ with an absolute (very large, $\approx 2^{95}$) constant, and $q_0 = O(M)$ gives $\sum_{i=0}^j q_i = O(M)$, hence $h = \ln(|U|/|E|) \le M\sum_{i=0}^j q_i + (j+1)\ln 4 = O(M^2)$.
- **Discrepancies with `.tex` and `cycle5_tensor_review.md`:**
  - *Minor placement note:* [fifth_root.tex](../paper/fifth_root.tex) states "Since $F \le 1/a$ everywhere, $F \le e^M$ on $U^2$" inside the $\mathbb{E}_{E_0^2}F > 1+2^{-7}$ derivation, though it is used in the next sentence for $\sigma_k \le e^M$.
  - *Schedule comparison:* [cycle5_tensor_review.md](cycle5_tensor_review.md) uses $\epsilon = 2^{-60}$, $0$-indexed $q_j \ge \max(2^{67}, M/((j+1)\ln(2M)))$, and an external initial $X_0$, yielding $\sigma_j \ge (1+2^{-7})(1+\epsilon)^j$ and net gain $\gg 1+j$. The main manuscript separates $q_0 = 16p_0 + 10000$ to avoid the $2^{50}$ floor on the first sift and is fully self-contained; both schedules are valid.

---

## 3. Two-Sided $L^p$ Flatness (§3 eq. (5) in `.md`, §4 `eq:flat` in `.tex`)

- **Pointwise convexity bounds:** For $t > 0$ and $r \ge 1$, $\frac{d}{dt}(t^r/r - (t-1)) = t^{r-1} - 1 \ge 0$ on $[1,\infty)$ gives $(t-1)_+ \le t^r/r$; $\frac{d}{dt}(t^{-r}/r - (1-t)) = 1 - t^{-r-1} \le 0$ on $(0,1]$ gives $(1-t)_+ \le t^{-r}/r$.
- **Exact cancellation in `eq:flat`:** Here $r_1 = Q/p \ge 1/\epsilon = 2^{44} > 1$ and $r_2 = q_j/p \ge Q/p > 1$, and $Z = F/\sigma > 0$ everywhere on $E^2$.
  - Applying the upper bound to $t = Z/(1+\epsilon)$ with $r = Q/p$ gives $(Z - (1+\epsilon))_+ \le (1+\epsilon)^{1-Q/p} \frac{p}{Q} Z^{Q/p}$. Since $\|Z^{Q/p}\|_{p,E^2} = \|Z\|_{Q,E^2}^{Q/p} \le (1+\epsilon)^{Q/p}$, the factor $(1+\epsilon)^{Q/p}$ **cancels identically**, leaving $\|(Z-1)_+\|_p \le \epsilon + (1+\epsilon)\frac{p}{Q} \le (2+\epsilon)\epsilon$ with no hidden factor.
  - Applying the lower bound to $t = Z$ with $r = q_j/p$ gives $\|(1-Z)_+\|_p \le \frac{p}{q_j}(\mathbb{E}_{E^2}[Z^{-q_j}])^{1/p} \le 4^{1/p}\frac{p}{q_j} \le 4^{1/64}\epsilon$.
  - Total: $\|Z - 1\|_p \le (2 + \epsilon + 4^{1/64})\epsilon < 3.04\epsilon < 5\epsilon$.
  - *(Comparison: [cycle5_tensor_review.md](cycle5_tensor_review.md) omits the $+\epsilon$ shift and maximizes $(z-1)^p z^{-Q}$ directly, paying $(1+\epsilon)^{Q/p} \le e^2$ for $\|(Z-1)_+\|_p \le e^2\epsilon$ and obtaining $\|Z-1\|_p \le 10\epsilon$; both approaches are valid, with `fifth_root.tex` giving the tighter constant.)*

---

## 4. Global Accounting & Integer Inversion (§7)

- **Added rank:** In Case (2b) at stopping index $j_t \ge 1$, $p_t \ge \frac{1}{2}\epsilon Q_t \ge \frac{2^{-45} M}{(j_t+1)\ln(2M)} \ge \frac{2^{-46} M}{j_t\ln(2M)}$ and $h_t = O(M^2)$, so $\Delta d_t = O(1 + h_t + (1+h_t)^2/p_t) = O(M^3 j_t \ln(2M))$ holds for all $j_t \ge 1$ (including $j_t = 1$, where $1+h_t = O(M^2) \le O(M^3\ln(2M))$).
- **Termination and rank sum:** Case (1) adds $0$ rank and log-density gain $\ge \ln(1+2^{-12})$; Case (2b) gives net log-density gain $s_t \ge c_1 j_t$ ($c_1 = \ln(1+\epsilon) > 0$) since $(1+2^{-12})(1+\epsilon)^{j_t-1} \ge (1+\epsilon)^{j_t}$. Because $\alpha_t \le 1$ and $\sum s_t \le \ln(1/\alpha_0) \le M$, there are $O(M)$ steps total, $\sum_{t\in(2\mathrm{b})} j_t \le M/c_1 = O(M)$, termination in Case (2a) is forced, and $d_{\mathrm{final}} \le 1 + \sum O(M^3 j_t\ln(2M)) = O(M^4\ln(2M))$.
- **Radius loss accumulation:** At step $t$ with $d_t \le d_{\mathrm{final}} = O(M^4\ln(2M))$:
  - Case (1) dilates twice by $[\lambda_t/2, \lambda_t]$ with $\lambda_t = 10^{-12}/(d_t+1)$, losing $O(\ln(2+d_t)) = O(\ln(2M))$.
  - Case (2b) dilates $B^{(t)} \to B_1^* \to B_2^*$, $2B_2^* = D \to U \to S \to R \to R' \to V$ with $r_0 = \min(\operatorname{rad}(R'), 2^{-15}/m_t)$ and $m_t = O(M^4)$. *Minor implicit step in [fifth_root.tex](../paper/fifth_root.tex):* writing $r_S/r_V \le 2r_S/r_0 \ll m_t(d_t+1)^2$ when $r_0 = 2^{-15}/m_t$ uses $r_S \le 1$ (which holds since $r_0^{\mathrm{init}} = 1$ and all dilations have scale $< 1$). Thus $r_t/r_{t+1} \ll m_t(d_t+1)^6 \ll (d_t+1)^6 M^4$, so each step loses $O(\ln(2+(d_t+1)M)) = O(\ln(2M))$ in log-reciprocal-radius.
  - Summing over $O(M)$ steps plus the terminal $B^{(t)} \to B_2^*$ dilations gives $\ln(1/\operatorname{rad}(B_2^*)) = O(M\ln(2M))$.
- **Terminal bound & integer inversion:** Combining $|B_2^*| \ge n(\operatorname{rad}(B_2^*)/8)^{d_{\mathrm{final}}}$ with $|B_2^*| \le 2/(a\gamma) \le 2e^{2M}$ yields $\ln n \ll M + M^4\ln(2M)\cdot M\ln(2M) \ll M^5\ln^2(2M)$. Embedding a maximal 3-AP-free set $S \subseteq [1,N]$ into $\mathbb{Z}/(2N+1)\mathbb{Z}$ preserves 3-AP-freeness since $|x+z-2y| \le 2N-2 < 2N+1$. For $N \ge 8$: if $M > \ln N$, then $r_3(N) < (4N+2)/N < 5$; if $2 \le M \le \ln N$, then $\ln(2M) \le 2\ln\ln N$, giving $M \gg (\ln N / (\ln\ln N)^2)^{1/5}$ and $r_3(N) \le N\exp(-c(\ln N/(\ln\ln N)^2)^{1/5})$ for all sufficiently large $N$.

---

## 5. Verification Execution

Ran `python -B erdos142/audit5_sift_schedule.py` (exact `fractions.Fraction` and integer checks, assertions enabled; exited with code 0 in 27s):
- `[1]` Exhaustive tilted-sift identity & Markov checks over $\mathbb{Z}/n\mathbb{Z}$ ($n \in \{3,5\}$, 3030 cases including 1056 with zero pairs and 2323 with empty outcomes) plus explicit $\mathbb{Z}/7\mathbb{Z}$ off-diagonal zero-pair probe.
- `[2]` Exact rational checks of initial-sift constants, $M \in \{2, 3, 10, 10^6, 10^{16}\}$ schedule monotonicity, $p \ge 64$, $p \ge \epsilon Q/2$, $O(M)$ harmonic sum bound, and comparison against `cycle5_tensor_review.md`.
- `[3]` Exact rational checks of $(t-1)_+ \le t^r/r$, $(1-t)_+ \le t^{-r}/r$, cancellation of $(1+\epsilon)^{Q/p}$, and $5\epsilon$ bound (`4*100^64 < 103^64`).
- `[4]` Worst-case rank/radius recurrence simulation up to $M = 10^4$, exhaustive integer embedding $[1,N] \to \mathbb{Z}/(2N+1)\mathbb{Z}$ for $N = 3\dots 25$ (and exact $r_3(N)$ equality for $N=3\dots 10$), and asymptotic inversion checks.
