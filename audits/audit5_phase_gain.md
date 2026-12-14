# Red-Team Audit 4 (`phase-incrementer`): Section 6 & Step Inheritance

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk).

**Scope audited:** `erdos142/cycle5_fifth_root.md` (§6 and §2/§7 interfaces) and `erdos142/fifth_root.tex` (§6–§7, `lem:phase`, `prop:increment`, and `thm:main` rank/radius accounting).  
**Verification script:** `erdos142/audit5_phase_gain.py` (run with `python -B erdos142/audit5_phase_gain.py`; all assertions passed).

## Verdict

**PASS — No mathematical breaks or fatal gaps found in §6 or the §2/§7 step-inheritance interface.**  
Every numerical constant, containment, regularity invocation, signed-sum avoidance, Parseval identity, symmetry usage, and rank/log-radius recursion holds unconditionally with comfortable margin. We record three minor `.md`/`.tex` discrepancies and notation nitpicks below; none affect validity.

---

## 1. Fourier Energy on $\Omega$ (§6)

- **Spectrum of $H(w)$:** Under §1 Haar normalization $\widehat{f}(g) = \mathbb{E}_x f(x)\overline{g(x)}$ and $f^\circ(x) = f(-x)$, real-valuedness of $\mu_{A'}$ gives $\widehat{\mu_{A'}^\circ}(g) = \overline{\widehat{\mu_{A'}}(g)}$, so $\widehat{F}(g) = \beta |\mathbb{E}_{A'} g|^2 =: W_g \ge 0$. Averaging $F(x-y+w) = \sum_g W_g g(x)\overline{g(y)}g(w)$ over independent uniform $x, y \in E$ yields
  $$H(w) = \sum_{g \in \widehat{G}} W_g x_g^2 g(w), \qquad c_g := W_g x_g^2 \ge 0, \quad x_g = |\mathbb{E}_E g| \in [0,1].$$
- **Upper bound on $H(0)$:** By (5) / `eq:flat`, $\|F/\sigma\|_{Q, E^2} \le 1+\epsilon$ with $Q = q_{j+1} \ge 2^{50} \ge 1$ and $F \ge 0$. By Jensen/Hölder, $H(0) = \mathbb{E}_{E^2} F \le (1+\epsilon)\sigma$.
- **Lower bound on $\Omega = \{g \in \widehat{G} : |\mathbb{E}_Y g| \ge 1/2\}$ (including $H(0) < \sigma$):**
  Since $Y \subseteq S$ is nonempty and $H(t-t') > (1-2^{-10})\sigma$ for all $t,t' \in Y$, averaging over $Y^2$ gives
  $$\sum_{g \in \widehat{G}} c_g |\mathbb{E}_Y g|^2 = \mathbb{E}_{t,t' \in Y} H(t-t') > (1 - 2^{-10})\sigma.$$
  Also $H(0) \ge \mathbb{E}_{Y^2} H > (1-2^{-10})\sigma$ (equivalently $H(0) = H(t_0 - t_0)$ for any $t_0 \in Y$). This holds even when $H(0) < \sigma$ (which can happen since $\sigma = \sigma_j$ is the $L^{q_j}$ norm on $E_{j-1}^2$, while $E = E_j \subseteq E_{j-1}$ only enforces $H(0) \ge 4^{-1/q_j}\sigma$ and $L^p$ closeness to $\sigma$). Off $\Omega$, $1 - |\mathbb{E}_Y g|^2 > 3/4$, so
  $$\sum_{g \notin \Omega} c_g \le \frac{4}{3}\sum_{g \in \widehat{G}} c_g (1 - |\mathbb{E}_Y g|^2) = \frac{4}{3}\big(H(0) - \mathbb{E}_{Y^2} H\big) < \frac{4}{3}(\epsilon + 2^{-10})\sigma.$$
  Subtracting from the conservative lower bound $H(0) > (1-2^{-10})\sigma$ (without assuming $H(0) \ge \sigma$) gives
  $$\sum_{g \in \Omega} W_g \ge \sum_{g \in \Omega} c_g > \left(1 - 2^{-10} - \frac{4}{3}(\epsilon + 2^{-10})\right)\sigma = \left(1 - \frac{7}{3\cdot 2^{10}} - \frac{4}{3\cdot 2^{44}}\right)\sigma > (1 - 2^{-8})\sigma.$$
  Verified in exact `Fraction` arithmetic (including an explicit $H(0) = (1 - 2^{-11})\sigma < \sigma$ test case).

---

## 2. Greedy Signed-Sum Phase Lemma (§6)

- **Containment & Regularity:** $S$ is regular of rank $d = \operatorname{rank}(U)$ and radius $r_S \in (0,1]$. Setting $m = \lceil 64(h_Y + 2) \rceil \ge 128$, `lem:bohr-reg`(2) gives regular $R$ at relative scale $s \in [\frac{1}{800m(d+1)}, \frac{1}{400m(d+1)}]$. By Bohr triangle inequality and symmetry ($-R = R$),
  $$m R \subseteq S_{ms} \subseteq S_{1/(400(d+1))}, \qquad S + mR \subseteq S_+ := S_{1 + 1/(400(d+1))}.$$
  Because $u_S = \frac{1}{400(d+1)} < \frac{1}{100d}$ for all $d \ge 1$, regularity of $S$ yields $|S_+| \le (1 + \frac{d}{4(d+1)})|S| < \frac{5}{4}|S| < 2|S|$.
- **Pointwise domination by $Z$:** Let $Z$ be the law of $s_0 + r_1 + \dots + r_m$ with independent uniform $s_0 \in S_+$ and $r_i \in R$. For every $y \in Y \subseteq S$ and every $(r_1, \dots, r_m) \in R^m$, $y - (r_1 + \dots + r_m) \in S + mR \subseteq S_+$, so $Z(y) = 1/|S_+| \ge 1/(2|S|) = \frac{1}{2 e^{h_Y}} \frac{1}{|Y|}$. Thus $\mathbb{P}_Y(y) \le 2 e^{h_Y} Z(y)$ pointwise on $G$.
- **Off-$\Gamma$ bound:** For $g \notin \Gamma = \{g : |\mathbb{E}_R g| \ge 1/2\}$, $|\mathbb{E}_Z g| = |\mathbb{E}_{S_+} g| \cdot |\mathbb{E}_R g|^m \le 2^{-m}$.
- **Greedy signed-sum avoidance:** $\Gamma = -\Gamma$ because $R$ is real-valued ($|\mathbb{E}_R \overline{g}| = |\mathbb{E}_R g|$). If $\sum_{i=1}^k \epsilon_i g_i \in \Gamma$ with $\epsilon_i \in \{-1,0,1\}$ not all zero, solving for the largest index $i_0$ with $\epsilon_{i_0} \neq 0$ places $g_{i_0} \in \pm \Gamma + \{\sum_{i < i_0} \epsilon'_i g_i\} = \Gamma + \{\sum_{i < i_0} \epsilon'_i g_i\}$, contradicting the greedy rule. When the process stops at $r < m$ steps (including $r = 0$, when $\Omega \subseteq \Gamma$), every $g \in \Omega$ decomposes as $\chi + \sum_{i=1}^r \epsilon_i g_i$ with $\chi \in \Gamma$ and $\epsilon_i \in \{-1,0,1\}$.
- **Product contradiction (including $h_Y = 0$):** If $m$ steps occurred, rotating $\omega_i \mathbb{E}_Y g_i = |\mathbb{E}_Y g_i| \ge 1/2$ and taking $\Phi(y) = \prod_{i=1}^m (1 + \frac{1}{4}\operatorname{Re}(\omega_i g_i(y))) > 0$:
  - Elementary bound $\ln(1+u) \ge u - u^2$ holds on $[-1/2, 1/2]$ (derivative $u(2u+1)/(1+u)$ has the same sign as $u$ on $[-1/2, 1/2]$), giving $\mathbb{E}_Y \ln(1 + \frac{1}{4}\operatorname{Re}(\omega_i g_i)) \ge \frac{1}{8} - \frac{1}{16} = \frac{1}{16}$, and by Jensen $\mathbb{E}_Y \Phi \ge e^{m/16}$.
  - Expanding $\Phi = 1 + \sum_{\epsilon \in \{-1,0,1\}^m \setminus \{0\}} c_\epsilon \sum \epsilon_i g_i$ gives $\sum_{\epsilon} |c_\epsilon| = (1 + 1/8 + 1/8)^m = (5/4)^m$, so $\mathbb{E}_Z \Phi \le 1 + 2^{-m}((5/4)^m - 1) \le 1 + (5/8)^m \le 2$.
  - Domination forces $e^{m/16} \le 4 e^{h_Y}$. Since $h_Y = \ln(|S|/|Y|) \ge 0$ and $m = \lceil 64(h_Y+2) \rceil$, we have $m/16 - h_Y \ge 3h_Y + 8 \ge 8$, and $e^8 > 2980 > 4$ (verified in exact `Fraction` arithmetic at $h_Y = 0$ and larger values).

---

## 3. Regular Common Radius $V$ & Next-Step Inheritance (§6 & §7)

- **Shift estimate on $R' = R_{c_0/(d+1)}$:** With $c_0 = 2^{-24}$, $u_R = \frac{c_0}{d+1} < \frac{1}{100d}$ for all $d \ge 1$. For $v \in R'$, $R + v \subseteq R_{1 + u_R}$, so $|(R+v)\setminus R| \le |R_{1+u_R}| - |R| \le 100d \cdot \frac{c_0}{d+1}|R| \le 100 c_0 |R|$, and $|(R+v)\triangle R| = 2|(R+v)\setminus R| \le 200 c_0 |R|$. Dividing $|(1-\chi(v))\mathbb{E}_R \chi| = |\mathbb{E}_R \chi - \mathbb{E}_{R+v} \chi| \le 200 c_0$ by $|\mathbb{E}_R \chi| \ge 1/2$ gives
  $$|1 - \chi(v)| \le 400 c_0 = \frac{25}{2^{20}} < \frac{32}{2^{20}} = 2^{-15} \qquad (\chi \in \Gamma,\ v \in R').$$
- **Common radius $r_0$ and triangle inequality on $V$:** With $r_0 = \min(\rad(R'), 2^{-15}/m)$ and regular $r_V \in [r_0/2, r_0]$ by `lem:bohr-reg`(2), $V = B(\Lambda(S) \cup \Lambda', r_V) \subseteq R' \subseteq S$. (In fact, since $r_S \le 1$, $d \ge 1$, and $c_0 = 2^{-24}$, we unconditionally have $\rad(R') \le \frac{2^{-24}}{1600m} < \frac{2^{-15}}{m}$, so $r_0 = \rad(R')$ always.) On the unit circle, $|1 - z^{-1}| = |1 - z|$ and $|1 - zw| \le |1 - z| + |1 - w|$, so for every $g = \chi + \sum_{i=1}^r \epsilon_i g_i \in \Omega$ and $v \in V$,
  $$|1 - g(v)| \le |1 - \chi(v)| + \sum_{i=1}^r |1 - g_i(v)| \le 400 c_0 + r \cdot \frac{2^{-15}}{m} < 2^{-15} + 2^{-15} = 2^{-14}.$$
- **Rank & log-reciprocal-radius audit (critical check):**
  - **Rank:** $B \to B_1^* \to B_2^* \to D=2B_2^* \to U \to S \to R$ all preserve rank $d = d_t$ (with $2B_2^*$ replacing $\Lambda(B)$ by $2^{-1}\Lambda(B)$, still containing the trivial character $1$). Adjoining $\Lambda'$ gives $\operatorname{rank}(V) = d_t + r < d_t + m$. Crucially, $p_0, q_j, \epsilon, j_t, h_t, p_t, h_{Y,t}, m$ all depend only on $M, a, \gamma, j_t$ and are **completely independent of $d_t$**, because all Bohr regularity scales use $1/(c(d_t+1))$ to cancel $d_t$. Thus $\Delta d_t = O(1 + h_{Y,t}) = O(M^3 j_t \ln(2M))$ sums over $\sum j_t = O(M)$ to $d_{\mathrm{final}} = O(M^4 \ln(2M))$ with no circularity.
  - **Radius:** Across one case (2b) step:
    $$\frac{r_t}{r_S} \le \frac{2}{\lambda}\cdot\frac{2}{\lambda}\cdot\frac{2}{\lambda}\cdot 4000(d_t+1) \ll (d_t+1)^4, \qquad \frac{r_S}{r_V} \le \frac{2 r_S}{\rad(R')} \le 1600 \cdot 2^{24} m (d_t+1)^2,$$
    so $r_t / r_V \ll m (d_t+1)^6 \ll M^4 (d_t+1)^6$. Since $d_t \le d_{\mathrm{final}} = O(M^4 \ln(2M))$, each step loses $\ln(r_t / r_V) = O(\ln(2 + (d_t+1)M)) = O(\ln(2M))$ in log-reciprocal-radius (and each case (1) step loses $O(\ln(2/\lambda)) = O(\ln(2M))$). Summing over $O(M)$ total steps (plus the terminal $B \to B_1^* \to B_2^*$) gives $\ln(1/\rad(B_2^*)) = O(M \ln(2M))$, matching §7 (`thm:main`). **No hidden $M^2$ or $\sqrt{d}$ factor enters $\ln(1/\rad(V))$.**
- **Compatibility with next step's §2 preparation:** $V$ is a regular Bohr set (containing $1$) of rank $d_{t+1} = d_t + r$ and radius $r_V \in (0, 1]$, and $A^{(t+1)} = (A' - x_1) \cap V \subseteq (A^{(t)} - x_0 - x_1) \cap V$ is nonempty (since $\alpha_{t+1} > 0$ and $0 \in V$) and 3-AP-free. The fact that $\Lambda(S) = 2^{-1}\Lambda(B^{(t)})$ uses halved characters is fully compatible with `def:bohr` and `lem:prep` at step $t+1$.

---

## 4. Parseval & Net Density Increment (§6)

- **Parseval lower bound:** For $g \in \Omega$, $|\mathbb{E}_V g| \ge 1 - \mathbb{E}_V |1 - g| \ge 1 - 2^{-14}$. Since $\mu_{A'} * \mu_V \ge 0$ and $\mathbb{E}_x(\mu_{A'} * \mu_V)(x) = 1$,
  $$\beta \|\mu_{A'} * \mu_V\|_\infty \ge \beta \|\mu_{A'} * \mu_V\|_2^2 = \sum_{g \in \widehat{G}} W_g |\mathbb{E}_V g|^2 \ge (1 - 2^{-14})^2 (1 - 2^{-8})\sigma.$$
- **Symmetry of $V$ and maximizing translate:** Choosing $x_1 \in G$ maximizing $(\mu_{A'} * \mu_V)(x_1)$, symmetry $-V = V$ ensures $x_1 - y \in V \iff y - x_1 \in V$, so
  $$\frac{|(A' - x_1) \cap V|}{|V|} = \frac{1}{|V|} \#\{y \in A' : x_1 - y \in V\} = a\beta (\mu_{A'} * \mu_V)(x_1).$$
  (Our script constructs an explicit asymmetric set counterexample confirming $-V = V$ is necessary for this sign.) Since $A' = (A - x_0) \cap B_1^* \subseteq A - x_0$, retaining $(A' - x_1) \cap V$ preserves 3-AP-freeness and gives relative $V$-density at least
  $$(1 - 2^{-11})(1 - 2^{-14})^2 (1 - 2^{-8})(1 + 2^{-7})(1+\epsilon)^{j-1}\alpha > (1 + 2^{-12})(1+\epsilon)^{j-1}\alpha.$$
  This holds for $j = 1$ (where $(1+\epsilon)^{j-1} = 1$) and for all $j \ge 1$, yielding net log-gain $\ge c_1 j$ with $c_1 = \ln(1+\epsilon) > 0$.

---

## 5. Minor `.md` vs. `.tex` Discrepancies & Notation Nitpicks (Non-Breaking)

1. **Fourier normalization on $Z$ (`fifth_root.tex` line 432 vs. `cycle5_fifth_root.md` line 139):**  
   In §1 (`fifth_root.tex` line 122), $\widehat{f}(g) = \mathbb{E}_{x \in G} f(x)\overline{g(x)}$ is Haar-normalized. In `lem:phase` (line 429–431), $Z$ is defined as a probability distribution / PMF ($\Prob_Y(y) \le 2 e^{h_Y} Z(y)$), which sums to $1$ rather than having mean $1$, so line 432's `$|\widehat{Z}(g)| = |\E_{S_+} g|\,|\E_R g|^m$` strictly denotes `$|\E_Z g|$` (or `$|\widehat{nZ}(g)|$`). `cycle5_fifth_root.md` line 139 avoids this by phrasing it as "the absolute character expectations of $Z$".
2. **Explicit $c_0$ and $r_0$ (`cycle5_fifth_root.md` line 143 vs. `fifth_root.tex` lines 451–457):**  
   `.md` leaves $c_0 > 0$ unspecified ("sufficiently small $c_0 > 0$") and writes "the smaller of the inherited and added tolerances", whereas `.tex` explicitly sets $c_0 = 2^{-24}$ and $r_0 = \min(\rad(R'), 2^{-15}/m)$.
3. **Scope of the $O(\ln(2+(d+1)M))$ loss (`lem:phase` vs. §7):**  
   `fifth_root.tex` lines 422 & 463 prove $\ln(r_S / \rad(V)) = O(\ln(2+(d+1)M))$ inside `lem:phase`, while §7 line 509 quotes $O(\ln(2+(d_t+1)M))$ for the full step from $r_t$ to $r_V$. Both are true because $r_t/r_S \ll (d_t+1)^4$ only adds $4\ln(d_t+1) + O(1)$, though the four prior dilations $B \to B_1^* \to B_2^* \to U \to S$ are absorbed silently in §7 line 509 (while `.md` line 143 states "all radius losses in the step total $O(\ln(2+(d+1)M))$").

---

## 6. Verification Output (`erdos142/audit5_phase_gain.py`)

Executed `python -B erdos142/audit5_phase_gain.py`:
- `[1/5]` Exact `Fraction` verification of (10), the $H(0) < \sigma$ edge case, $\ln(1+u) \ge u - u^2$ on $[-1/2, 1/2]$, Taylor-verified $e^{m/16 - h_Y} > 4$ at $h_Y \in \{0, 0.1, 1, 10, 1000\}$, $Z$-mean $\le 1 + (5/8)^m < 2$, $400 \cdot 2^{-24} < 2^{-15}$, $\rad(R') < 2^{-15}/m$, and (11) margin $> 1 + 2^{-12}$.
- `[2/5]` Section 7 rank & log-reciprocal-radius simulation across $M \in \{20, 50, 200\}$.
- `[3/5]` Exact finite-group check on $\mathbb{Z}/101\mathbb{Z}$ for $H(w) = \sum_g W_g x_g^2 g(w)$, Parseval identity, and $|(A'-x_1)\cap V|/|V| = a\beta(\mu_{A'}*\mu_V)(x_1)$.
- `[4/5]` Explicit counterexample on $\mathbb{Z}/7\mathbb{Z}$ showing Bohr symmetry $-V = V$ is necessary for the recentering sign.
- `[5/5]` Constructive greedy signed-sum algorithm and regular Bohr set $V$ construction on $\mathbb{Z}/257\mathbb{Z}$, $\mathbb{Z}/101\mathbb{Z}$ ($r_2 = 1$), and $\mathbb{Z}/307\mathbb{Z}$ ($r_3 = 5$, checking all $3^5 - 1$ nonempty signed sums avoid $\Gamma$).
