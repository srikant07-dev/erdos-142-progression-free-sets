# Three polynomial pieces give a sharper progression-free construction

12 December 2026. Internally proved and independently checked. The numerical inequalities below are proved by [an exact rational checker](../checks/cycle1_lower.py) and a [second implementation](../checks/check_cycle1_independent.py). This note gives the geometric proof separately. All logs are natural.

## Result and comparison

Write \(r_3(N)\) for the maximum size of a subset of \([1,N]\cap\mathbb Z\) without nonconstant three-term progressions. Put \(L=\log N\). For all sufficiently large integers \(N\), the construction gives
\[
 \log(N/r_3(N)) \le \sqrt{-8\log r}\sqrt L+O(L^{1/4}),
 \qquad r=0.580042914029400614.
\]
In particular \(\sqrt{-8\log r}<2.087396825661881053\).
For all odd integers \(m\ge3\), uniformly as \(D\to\infty\), it also gives
\[
 r_3((\mathbb Z/m\mathbb Z)^D)\ge m^{D-2}r^D\exp[-O(\sqrt D)].
\]

Here are rigorous bounds for the **untrimmed** operator growth \(\rho_c\) and the corresponding coefficient \(\sqrt{-8\log\rho_c}\). The new construction uses a strictly positive fixed trim, for which the lower endpoint of the second rate interval remains valid.

| Slope \(c\) | Lower and upper endpoints for \(\rho_c\) | Lower and upper endpoints for coefficient |
|---|---|---|
| 1.590885 | (0.580042914029400596, 0.580042914029400597) | (2.087396825661881108, 2.087396825661881112) |
| 1.590885030788 | (0.580042914029400614, 0.580042914029400615) | (2.087396825661881048, 2.087396825661881053) |

The previously reported rounded threshold 2.087396826 was already met by the old tuned proof (earlier working note). The new bound makes a strict improvement even against that proof's actual unrounded leading constant, by more than \(5.5\cdot10^{-17}\). The improvement is mathematically tiny. The remainder comes from a fresh fixed-trim argument, following the compact proof (earlier working note). Its implicit constants can be large. There is no optimality assertion, effective finite crossover, priority claim, upper bound on set size, or solution of [Erdős #142](https://www.erdosproblems.com/142).

## 1. Three-piece arithmetic

On \(J=[1/4,1]\) write \(h=2/3,\ \ell(x)=h-cx/4,\ u(x)=h+cx/2\). Define the positive operator on bounded measurable functions
\[
 K_cf(x)=c^{-1}\int_{\ell(x)}^{u(x)}f(\min(1,y))\,dy .
\]
For either rational slope set \(a=2/(3c),\ b=4(h-a)/c\). The critical observation is
\[
 1/4<\ell(1)<a<\ell(1/4)<b<u(1/4)<1<u(1).
\]
Also \(u(a)=1,\ \ell(b)=a\). Thus neither moving endpoint ever passes through \(b\). If \(f\) consists of three polynomial pieces cut at \(a,b\), the primitive \(P\) of the integrand is polynomial on each of these three intervals and affine above one. It is continuous even if \(f\) jumps at the cuts. Number those primitive pieces \(P_0,P_1,P_2,P_3\) in increasing order. Substitution shows that \(cK_cf\) has exactly the following representation on the three intervals, respectively:
\[
 P_2(u)-P_1(\ell),\qquad P_3(u)-P_1(\ell),\qquad P_3(u)-P_0(\ell).
\]
In particular **the partition never needs to be refined** under iteration. Each application raises the degree by at most one. Only the last polynomial supplies \(f(1)\), including the mass from clipping above one.

Start from 1, apply \(K_c\) 27 times, dividing each output by its value at one. This is a discovery procedure. The checker proposes rational polynomials \(f\) by computing this procedure with 50 decimal digits and rounding monomial coefficients to multiples of \(10^{-29}\). The verification starts afresh from these proposed rationals. No convergence speed or floating-point error bound is used. At either internal endpoint one can choose either neighboring value since both closed-interval inequalities are tested and the integral there is unaffected.

For a polynomial \(p\) on \([s,t]\), expand \(p(s+(t-s)z)=\sum_{i=0}^n p_i z^i\). The Bernstein coefficients are
\[
 B_k=\sum_{i=0}^k p_i\,\frac{\binom{k}{i}}{\binom n i}.
\]
Indeed \(\binom nk\binom ki=\binom ni\binom{n-i}{k-i}\) and summation against \(z^k(1-z)^{n-k}\) recovers the polynomial. The Bernstein basis is nonnegative and sums to one, so the extreme \(B_k\) bound \(p\) everywhere. On all three intervals the checker proves, with \(r_c,R_c\) the corresponding rate endpoints above,
\[
 1/10<f<2,\qquad K_cf-r_cf>4\epsilon_c,\qquad K_cf-R_cf<0
\]
using \(\epsilon_c=0\) at the old slope and \(10^{-20}\) at the new one. The two minimum positive lower residual bounds before the trim debit are approximately \(8.70\cdot10^{-20},1.22\cdot10^{-19}\). The exact comparisons use rational arithmetic.

Since the inequalities are uniform with strict positive margins, iteration by positivity bounds the exponential growth of \(K_c^j1\) between the two strict endpoints. More precisely \(\|K_c^j\|=\|K_c^j1\|_\infty\) in the supremum norm by positivity. Submultiplicativity gives a limiting \(j\)-th root \(\rho_c\), and comparison with \(f\) bounds it strictly on both sides. Every positive bounded eigenfunction bounded away from zero gives this same rate. For the coefficient bounds, expand \(-8\log x=16\sum_{i\ge0} z^{2i+1}/(2i+1)\) with \(z=(1-x)/(1+x)\). After 28 terms the remainder is between zero and \(16z^{57}/(57(1-z^2))\). The code compares these rational endpoints to the squares of the stated decimal limits.

## 2. Realization by height lifts

Use the new slope, \(\epsilon=10^{-20}\), and tori with Haar probability. The inductive block consists of a measurable set \(A\subset\mathbb T^d\), target \(t\), score \(x:A\to J\) with score sum at most two on triples summing to \(t\), potential \(0\le F\le M\), and diagonal map \(\Phi\) with positive powers of two or ones on the diagonal. On every \(p+q=2w\) in \(A\) require
\[
 F(p)+F(q)-2F(w)\ge \|\Phi(p-q)\|^2,
\]
where squared norm sums the squared distances of coordinates to the nearest integer. The seed \((0,1/2)\) has \(t=0,\ x(z)=1-z,\ F(z)=2z^2,\ M=1,\ \Phi=1\). A target triple sums in real coordinates to one and a midpoint is a real midpoint, proving both conditions.

Add one height \(v\) to a coordinate \(z\in\mathbb T^d\). Keep
\[
 \begin{array}{ll}
 \text{low:}&z\in A,\quad 1/2-x(z)/2<v<1/2-\epsilon,\\
 \text{high:}&b=t-2z\in A,\quad 1/2+\epsilon<v<1/2+x(b)/4 .
 \end{array}
\]
The new target is \((t,1/2)\), score \(\min(1,h+c(1/2-v))\), and covering \((2\Phi(z),v)\). The score lies in \(J\) by the inequalities in Section 1. Doubling preserves Haar probability, so integration of any new score test function over this block is integration of \(K_{c,\epsilon}f(x)\) over \(A\), with the operator obtained by removing two height intervals of length \(\epsilon\) from \(K_c\). This follows by changing variables from \(v\) to \(h+c(1/2-v)\). The missing weighted integral for the polynomial witness is at most \(4\epsilon\), proving \(K_{c,\epsilon}f\ge rf\). This estimate is uniform in the old score. Iteration and \(1/10<f<2\) give volume at least \(r^j/40\) after \(j\) lifts.

The only possible real target height sums are \(1/2\) and \(3/2\). At \(1/2\) all three are low and the three inherited scores exceed \(3-2(1/2)=2\) in total, impossible. At \(3/2\) the three unclipped scores sum to two. Clipping preserves the required inequality.

For a midpoint write \(\Delta=v_p+v_q-2v_w\in\{-1,0,1\}\). At \(-1\) both endpoints must be low and the middle high, since heights lie in \((0,3/4)\). The inherited endpoints and \(t-2z_w\) then sum to the old target. Their scores strictly exceed \(2-2(v_p+v_q)+4(v_w-1/2)=2\) in total. Thus \(\Delta\ge0\).

Set \(H(v)=v^2+(v-1/2)_+\), \(B=(16M+2(d+1)+4)/\epsilon\), and take \(F'=BH(v)+4F(\text{inherited point})\), using \(z\) or \(t-2z\) as appropriate. Since \(H<1\) use \(M'=B+4M\). The hinge has nonnegative defect by convexity and monotonicity, while the square contributes
\[
 (v_p-v_q)^2/2+\Delta(v_p+v_q+2v_w)/2 .
\]
At \(\Delta=1\) the second term is at least \(1/2\). At \(\Delta=0\) with opposite charts the hinge contributes at least \(\epsilon\), since its defect equals the smaller endpoint distance to the seam. Either surplus times \(B\) pays the worst inherited defect \(-8M\) and covered old squared distance at most \(d/4\). If \(\Delta=0\) and both endpoints share a chart then so does the middle. The inherited triple is a midpoint. For low endpoints the old defect times four suffices by \(\|2u\|\le2\|u\|\), and for high endpoints their inherited difference already contains the factor \(-2\). In every case \(B\ge2\) pays the height distance. This proves the induction.

## 3. All dimensions and integer transfer

In dimension \(D\) take \(j=\lfloor\sqrt D\rfloor\), use \(\lfloor D/(j+1)\rfloor\) independent blocks of \(j\) lifts, and fill leftover coordinates with seed intervals. Use the sum of potentials and product of coverings. The defect condition adds coordinatewise. The volume \(V\) and potential bound \(M_D\) satisfy
\[
 -\log V\le -D\log r+O(\sqrt D),\qquad \log(1+M_D)=O(\sqrt D).
\]
Indeed each full block loses only a constant beyond \(-(j+1)\log r\), and there are \(O(\sqrt D)\) blocks including leftovers. The range recurrence grows at most exponentially in \(j\) since \(\epsilon\) is fixed.

A potential band of width \(w>0\) has mass at least \(V/(1+M_D/w)\) for some choice of band, by partitioning the potential interval. All contained midpoint endpoint differences have covered squared norm at most \(2w\). Use \(w=DN^{-2/D}/(16\pi e)\). The set of torus points with squared norm at most \(2w\) has mass at most \((4\pi e w/D)^{D/2}=2^{-D}/N\), by integrating \(\exp((D/(4w))(2w-\|x\|^2))\) over Euclidean space in nearest representatives. For a Haar slope \(\alpha\), each \(\Phi(n\alpha)\) for \(1\le n<N\) is Haar. The union bound permits a slope avoiding this ball simultaneously. Translation averaging gives at least \(NV/(1+M_D/w)\) integers in the band under \(n\mapsto n\alpha+\tau\). Any nonconstant progression would contradict avoidance for its positive endpoint difference. Thus
\[
 \log(N/r_3(N))\le -D\log r+2L/D+O(\sqrt D).
\]
Taking \(D\) nearest \(\sqrt{2L/(-\log r)}\) proves the claim, since rounding changes the leading expression by \(O(1)\).

For odd \(m\), translation averaging on the torus \(m\)-torsion grid with \(w=1/(4m^2)\) gives at least \(m^D V/(1+4m^2M_D)\) points. Any nonzero step has nonzero endpoint difference, and the covering is injective on this grid, so the squared distance would be at least \(1/m^2>2w\). This proves the uniform odd-modulus result.

## Verification and limitations

The second implementation reads [frozen integer coefficients](../checks/cycle1_witness.json) in increasing degree with denominator \(10^{29}\). It splits each piece into four intervals. It evaluates the operator at their centers by integrating separately on each overlap, recovers the remaining coefficients from \( (K_cf)'=f(\ell)/4+f(\min(1,u))/2\) on the open pieces, and bounds the oscillation on each rescaled interval by the absolute sum of nonconstant coefficients. The comparison of constants uses alternating exponential bounds instead of the logarithm series. Run `python -B check_cycle1_independent.py`. Both damaged witness tests must fail at the residual test. The audit notes (earlier working note) describe the separate geometric review.

Run `python -B cycle1_lower.py` from this directory. The standard-library checker rejects disabled assertions. It also deliberately tests the old slope at the new rate and requires rejection. It checks the polynomial inequalities and coefficient arithmetic, leaving the geometry and asymptotic transfer to the proof above. [Lean verification](../lean/Cycle1Height.lean) covers the algebraic height lemmas listed in the verification record (earlier working note). The three-piece method is specific to the interval inequalities of Section 1. It does not determine the best possible slope or exclude improvements from different lifts.
