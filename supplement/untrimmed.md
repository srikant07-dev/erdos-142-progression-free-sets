# Untrimmed construction (excerpt from cycle5_tower_constructions.md)

## 1. Theorem 1: Untrimmed $C^{1,1}$ Convex-Displacement Tower

### 1.1 State, Displacement, and Exact Legality Proof

Work on the state interval $I = [S_0, S_1] = [-3/8, 5/8]$ with rational parameters
\[
 a = \frac{654}{1000} = \frac{327}{500},\qquad
 k = \frac{272}{1000} = \frac{34}{125},\qquad
 \beta = \frac{a}{2k},\qquad
 g = \beta - 2a = \frac{327}{272} - \frac{327}{250} = -\frac{3597}{34000},
\]
and smooth hinge parameters $c_1 = 26/100$, $\delta = 1/24$. Define the $C^{1,1}$ convex displacement offset $p : [S_0, S_1] \to \mathbb R$ by
\[
 p(s) = \begin{cases}
 0, & s \le 1/4,\\[2pt]
 \dfrac{c_1(s - 1/4)^2}{2\delta}, & 1/4 < s < 1/4 + \delta,\\[6pt]
 c_1\bigl(s - 1/4 - \delta/2\bigr), & s \ge 1/4 + \delta,
 \end{cases}
\]
and set $v(s) = gs + 2ap(s)$. Note that:
- $p \in C^{1,1}([S_0, S_1])$ with $0 \le p'(s) \le c_1 = 0.26 < 1$ and $0 \le p''(s) \le c_1/\delta = 6.24$ piecewise, so $p$ is convex ($2p(s_Y) - p(s_X) - p(s_Z) \le 0$ whenever $s_X + s_Z = 2s_Y$) and satisfies the exact Taylor second-difference bound
  \[
   0 \le p(s_X) + p(s_Z) - 2p(s_Y) \le \frac{c_1}{4\delta}(s_X - s_Z)^2 \qquad (s_X + s_Z = 2s_Y).
  \]
- $0 \le p(s) \le (s - 1/4)_+$ and $p(s) \le p(5/8) = c_1(3/8 - 1/48) = (26/100)(17/48) = 442/4800 = 221/2400 < 1/4$ everywhere.
- With $A(s) = v(s) - a/3$, $B(s) = A(s) + 2a(1/2 + \min(0, s))$, $D(s) = -2A(s)$, $E(s) = D(s) - 4a\min(1/4, \max(0, s))$, the checker verifies $S_0 \le A(s) \le B(s) \le S_1$ and $S_0 \le E(s) \le D(s) \le S_1$ on all $N = 4096$ subintervals of $[S_0, S_1]$ (explicitly accounting for the unique critical point $s_{\mathrm{crit}} = 1/4 - g\delta/(2ac_1) \in (1/4, 1/4+\delta)$ of $v$).

For a block of depth $m \ge 2$ on $\mathbb T^m$:
- At row $0$ (root), $s_0 = 0$.
- On nonterminal rows $0 \le j \le m-2$, a point $(z, y) \in \mathbb T^j \times \mathbb T$ at state $s$ is legal if
  \[
   p(s) < y < \min\bigl(3/4 + p(s),\ 1/2 + s\bigr), \qquad y \neq 1/2 + p(s),
  \]
  partitioned at the seam $1/2 + p(s)$ into Low ($I = z$, $s' = gs + a(2y - 1/3)$) and High ($I = t - 2z$, $s' = -2gs + a(8/3 - 4y)$), where $t$ is the inherited target (with $t = 0$ at root, updated by $t' = (t, 1/2)$).
- At the terminal row $j = m-1$, $y \in (1/6, 1/2)$.

**Target exclusion (zero trim $\epsilon = 0$):** Suppose three legal points at level $m$ have states summing to zero and angular vectors summing to the target $(t, 1/2)$. Since $y_i < 1/2 + s_i$ and $s_0 + s_1 + s_2 = 0$, we have $0 < y_0 + y_1 + y_2 < 3/2$. Congruence to $1/2 \pmod 1$ forces $y_0 + y_1 + y_2 = 1/2$. Because $y_i > p(s_i) \ge 0$, every $y_i < 1/2 \le 1/2 + p(s_i)$, placing all three in the Low branch. Then $s'_0 + s'_1 + s'_2 = g(s_0+s_1+s_2) + a(2(y_0+y_1+y_2) - 1) = 0$ and the inherited angular vectors sum to $t$. Induction reaches the terminal row $(1/6, 1/2)$, whose sum lies in $(1/2, 3/2)$, contradiction.

### 1.2 Exact PWL Eigenfunction Enclosure and Root Volume

The untrimmed transfer operator is
\[
 Tf(s) = \frac{1}{2a}\int_{A(s)}^{B(s)} f(z)\,dz + \frac{1}{4a}\int_{E(s)}^{D(s)} f(z)\,dz.
\]
Partition $[S_0, S_1]$ into $N = 4096$ uniform cells $[s_i, s_{i+1}]$ of width $h = 1/N$ (noting $0$ and $1/4$ are knots). Let $f$ be the continuous piecewise-linear function interpolating rational knot values $f_0, \dots, f_N \in (0, 1]$. On each cell $[s_i, s_{i+1}]$, $Tf$ is continuously differentiable with piecewise continuous derivative $(Tf)'$, and by exact double integration of the chord remainder,
\[
 \bigl|(Tf)(s) - \operatorname{chord}(Tf)(s)\bigr|
 = \left|\frac{1}{h}\int_{s_i}^s\int_s^{s_{i+1}}\bigl((Tf)'(u) - (Tf)'(w)\bigr)\,dw\,du\right|
 \le \frac{h}{4}\,\Delta_i\bigl((Tf)'\bigr),
\]
where $\Delta_i((Tf)')$ is bounded in exact rational arithmetic from the range of $X'(s)f(X(s))$ over $X \in \{A, B, E, D\}$ on $[s_i, s_{i+1}]$. `verify_theorem1_operator_and_root` certifies globally on $[S_0, S_1]$:
\[
 \lambda_0 f \le Tf \le R_0 f, \qquad
 \lambda_0 \ge 0.58028953 > \frac{116057}{200000} = 0.580285,\qquad
 R_0 \le 0.58029078.
\]
Since $[I_0, I_1] = [-16/100, -2/100] \subset [A(s), B(s)]$ for all $s \in [S_0, S_1]$, the normalized transition $P_s(g) = T(fg)(s)/(Tf)(s)$ satisfies the 1-step Doeblin minorization $P_s(g) \ge \alpha \nu(g)$ with $\alpha = (2a \sup Tf)^{-1}\int_{I_0}^{I_1} f(z)\,dz > 1/15$. Standard Perron–Frobenius contraction yields a continuous positive eigenfunction $v$ with $Tv = \rho v$, $\lambda_0 \le \rho \le R_0$, and normalizing $\sup(v/f) = 1$:
\[
 \operatorname{osc}(v/f) \le \frac{R_0 - \lambda_0}{\alpha \lambda_0} \le 2.24\cdot 10^{-5},\qquad
 (1 - 2.24\cdot 10^{-5}) f \le v \le f.
\]
Propagating the exact terminal mass $V_1(s) = 1/3$ via $V_2(s) = (1/2 + \min(0, s) + \min(1/4, \max(0, s)))/3$ through four PWL steps $V_2 \to V_6$ (subtracting exact cell chord errors at each step and checking $m = 2,\dots,5$ at $s=0$ directly) certifies $V_m(0) \ge c_{\text{root}} \rho^m$ for all $m \ge 2$ with $c_{\text{root}} > 0.4949 > 0.49$.

### 1.3 Untrimmed Perspective Potential and Exclusion of $\Delta = -1$

Define the seam coordinate $u(s, y) = y - 1/2 - p(s)$, so $u \in (-1/2, 0)$ in Low and $u \in (0, 1/4)$ in High. With $(A_-, T_-) = (2, 1/10)$, $(A_+, T_+) = (1, 8/100)$, $\epsilon_y = 8/100$, set
\[
 g(u) = A_\pm \begin{cases} u^2, & |u| \le T_\pm,\\ T_\pm(2|u| - T_\pm), & |u| \ge T_\pm, \end{cases}
 \qquad G(u, z) = (1 - z/2)\,g\left(\frac{u}{1 - z/2}\right).
\]
Then $H = -\min_{u \in [-1/2, 0]}(u + g(u)) = 0.32$ and $S = H + p(5/8) + 1/4 + g(1/2)/2 + \epsilon_y < 0.7789$. Define inductively from $f_{m-1}(y) = y^2$ (terminal) upward to $j = 0$:
\[
 f_j(s, y) = \frac{H + (y - 1/2) + G\bigl(u(s, y),\, f_{j+1}(s', y')\bigr) + \epsilon_y y^2}{S} \in [0, 1].
\]
Let $b_* = 10^{-18}$, $\epsilon_{\text{loss}} = 10^{-5}$, $\text{loss} = 0.9999$, and set the inherited weight multiplier $m(u) = \text{loss}\,A_\pm\min(|u|, T_\pm)^2/(2S) < 1/2$ (with $m(u) \le (A_\pm/(2S)) u^2 < 2u^2$, so inherited weights sum to $< 2b_*$). Let $c_s \approx 0.8024$ be the exact rational constant verified in Suite 2. We prove inductively for all legal torus midpoints $X + Z = 2Y$ with $s_j(X) + s_j(Z) = 2s_j(Y)$:
\[
 f_j(X) + f_j(Z) - 2 f_j(Y) + c_s\bigl(s_j(X) - s_j(Z)\bigr)^2 \ge \sum_{r=j}^{m-1} b_r(X)\,\|\Phi_X(X - Z)_r\|_{\mathbb T}^2,
 \tag{1}
\]
where $\Phi_X$ multiplies lower coordinates by $1$ on Low and $2$ on High (preserving Haar measure and torus norms). At the root $j = 0$, $s_0(X) = s_0(Z) = 0$, so $c_s(s_0(X) - s_0(Z))^2 = 0$.

**Case-by-case check of the induction step (all modular wraps $\Delta = y_X + y_Z - 2y_Y \in \{-1, 0, +1\}$):**
1. **$\Delta = -1$ (Impossible at $\epsilon = 0$):**
   If $(X, Y, Z)$ is $(L, H, L)$, then $s'_X + s'_Z + s'_Y = 0$ and the inherited angular vectors sum to the inherited target, contradicting target exclusion (including at $j = m-2$, where the terminal row sum lies in $(1/2, 3/2)$). Otherwise, either $Y$ is Low or an endpoint is High; using strict open bounds $y_X > p(s_X)$, $y_Z > p(s_Z)$, $y_Y < 3/4 + p(s_Y)$ in [FrontierCarry.lean](../lean/FrontierCarry.lean) (`other_negative` at $e=0$) forces $2p(s_Y) - p(s_X) - p(s_Z) > 0$. This contradicts convexity of $p$ since $s_X + s_Z = 2s_Y$. Thus $\Delta = -1$ never occurs.
2. **$\Delta = +1$:**
   The linear term gives $(y_X - 1/2) + (y_Z - 1/2) - 2(y_Y - 1/2) = +1$, $2G(u_Y, f_{j+1}(Y)) \le g(2u_Y) \le \max(g_-(1), g_+(1/2)) < 0.23$, and $\epsilon_y(y_X^2 + y_Z^2 - 2y_Y^2) \ge \epsilon_y/2$. Dividing by $S$ strictly exceeds $3b_*$, covering the right-hand side.
3. **$\Delta = 0$, opposite branches:**
   Put $s_u = (u_X + u_Z)/2$ and $\eta = s_u - u_Y = (p(s_X)+p(s_Z)-2p(s_Y))/2 \in [0, \eta_{\text{coeff}}(s_X-s_Z)^2]$, where $\eta_{\text{coeff}} = c_1/(8\delta) = 0.78$. Notice $G(u_X, f_X) + G(u_Z, f_Z) \ge g(u_X) + g(u_Z) \ge 0$, and $2G(u_Y, f_Y) \le g(2u_Y)$:
   - *Subcase 3a ($u_X$ and $u_Z$ have opposite signs):* By monotonicity of $g_\pm$ away from zero, $g(2s_u) \le g(u_X) + g(u_Z)$ regardless of $A_- \ne A_+$, and $|g(2u_Y) - g(2s_u)| \le 4\max(A_- T_-, A_+ T_+)\eta_{\text{coeff}}(s_X - s_Z)^2$. Also $|u_X| \le |u_X - u_Z| \le |d| + c_1|s_X - s_Z|$.
   - *Subcase 3b ($u_X$ and $u_Z$ share the same sign while $u_Y$ has the opposite sign):* Since $\eta = s_u - u_Y \ge 0$, we must have $u_X, u_Z > 0$ and $u_Y < 0$ with $0 < s_u < \eta$ (branch pattern $(H, L, H)$). Then $0 < -2u_Y = 2(\eta - s_u) < 2\eta$, so $G(u_X, f_X) + G(u_Z, f_Z) - 2G(u_Y, f_Y) \ge -g_-(2u_Y) \ge -4 A_- T_- \eta \ge -4\max(A_- T_-, A_+ T_+)\eta_{\text{coeff}}(s_X - s_Z)^2$, using $g_-(w) \le 2A_- T_- |w|$ everywhere. Moreover, $0 < u_X < u_X - u_Y = (y_X - y_Y) - (p_X - p_Y) \le |d|/2 + c_1|s_X - s_Z|/2 \le |d| + c_1|s_X - s_Z|$.
   In both subcases, the $\epsilon_y y^2$ term supplies $\epsilon_y d^2/(2S)$, and the bound on $|u_X|$ bounds the inherited weights by $6b_*(d^2 + c_1^2(s_X - s_Z)^2)$, absorbed by $\epsilon_y/(2S)$ and $c_s$.
4. **$\Delta = 0$, same branch:**
   Write $D_{\text{old}}$ for the inherited covered norm sum. By joint convexity of $G$ and convexity in $z$,
   \[
    G(u_X, f_X) + G(u_Z, f_Z) - 2G(s_u, f_Y)
    \ge \tfrac{1}{2}A_\pm \min(|s_u|, T_\pm)^2 D_{\text{old}} - \tfrac{1}{2}A_\pm T_\pm^2 c_s(s'_X - s'_Z)^2,
   \]
   and shifting $s_u \to u_Y$ costs at most $4\max(A_- T_-, A_+ T_+)\eta_{\text{coeff}}(s_X - s_Z)^2/S$. In Low, $(s'_X - s'_Z)^2 \le 2g^2(s_X - s_Z)^2 + 8a^2 d^2$; in High, $(s'_X - s'_Z)^2 \le 8g^2(s_X - s_Z)^2 + 32a^2 d^2$. Because $\max(m_L^{\max} 2g^2, m_H^{\max} 8g^2) < 1/10$ and $\max(m_L^{\max} 8a^2, m_H^{\max} 32a^2) c_s < \epsilon_y/(2S)$, both $c_s(s_X - s_Z)^2$ and $\epsilon_y d^2/(2S)$ close the recursion. If $|d| + c_1|s_X - s_Z| \le 2\epsilon_{\text{loss}}|u_X|$, then $|s_u| \ge (1-\epsilon_{\text{loss}})|u_X|$ pays the inherited $m(u_X) D_{\text{old}}$; otherwise $b_*|u_X|^2 < (b_*/(2\epsilon_{\text{loss}}^2))(d^2 + c_1^2(s_X - s_Z)^2)$ pays all inherited weights directly.

### 1.4 Martingale Drift Certificate and All-Length Bound

Define the Markov transition $P_s(dy) = \frac{v(s')}{\rho v(s)}\mu_s(dy)$ and $Z(u) = -\ln m(u)$. Using $M_{\text{bins}} = 1024$ bins on $[S_0, S_1]$, $K_u = 48$ subintervals per branch, exact `log_bounds` series enclosures, and the certified eigenfunction ratio $(1+\operatorname{osc}(v/f))/(1-\operatorname{osc}(v/f))$, Suite 2 verifies a nonnegative rational step function $a(s)$ on $[S_0, S_1]$ such that
\[
 P_s\bigl[Z(u) + a(s')\bigr] - a(s) \le D_* \le 5.2730 < 5.30 \qquad \forall s \in [S_0, S_1].
\]
Exactly as in [cycle3_construction.md](cycle3_construction.md) §§3 & 6 (using bounded conditional second moment of $Z(u) + \Delta a$, martingale stopping at $\pm m^{2/3}$, $V_m(0) \ge c_{\text{root}} \rho^m$ with $c_{\text{root}} > 0.4949$, block count $J \approx \sqrt{\beta D / (D_*/2)}$ with $\beta = -\ln c_{\text{root}}$, union bound over $2^D$ diagonal coverings $\Phi_X$, and translation averaging over height bands of width $w = D N^{-2/D}/(64\pi e)$), we obtain
\[
 \ln(N/r_3(N)) \le \sqrt{8 A_* L} + \sqrt{2\beta D_*}(2/A_*)^{1/4} L^{1/4} + O(\ln L),
\]
where exact rational log enclosures certify $\sqrt{8A_*} < 2.08659$ and $\sqrt{2\beta D_*}(2/A_*)^{1/4} < 3.80$ (vs. $13.57$ in Cycle 4).

---
