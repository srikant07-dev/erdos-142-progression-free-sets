# An explicit fourth-root remainder from bounded perspectives and endpoint-dependent covers

13 December 2026. Working proof. All logarithms are natural. The [formal question](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/142.lean) asks for an equivalent with relative error tending to zero. Here is a quantitative construction for \(k=3\).

**Theorem.** Let \(\rho\) be the exact optimal stationary growth rate in [the affine switching theorem](cycle2_lower.md). For all sufficiently large integers N, putting \(L=\log N\), one has
\[
 \log(N/r_3(N)) \le \sqrt{-8\log\rho}\,\sqrt L+
                    (0.994+o(1))L^{1/4}.
\]
In fact the certified constant is strictly below 0.994. Neither the exponent nor the leading constant changes. The [previous full-height construction](cycle2_no_trim.md) gave \(O(L^{1/4})\) without an explicit coefficient. The earlier explicit binary calculation (earlier working note) used a different slope and had an additional \(\sqrt{\log L}\) in this term. There is no priority or optimality claim for this correction.

Four ingredients enter. A perspective of a convex function controls midpoint triples with no strip deletion inside a unary chain. One can choose the old-coordinate covering separately at each endpoint, paying for all possibilities in the final union bound. A martingale then bounds products of the varying weights along every suffix of almost every chain, which permits one deterministic ellipsoid across the surviving set. Finally, three moments of the input width suffice for a useful binary-join gain, without discretizing the join distributions.

## 1. Support and scores

Write \(c\) for the maximizing slope, \(C=1.590885030788,\ e=10^{-11}\), \(J=[1/4,1]\). Use the stationary conclusions from [cycle 2, Section 2](cycle2_lower.md). In particular \( |c-C|<e\), \(r=.580042914029400614<\rho<R=.580042914029400616\). On J,
\[
 K_c g(x)=\int_{-x/2}^{x/4}g(y(u))\,du,\qquad
 y(u)=\min(1,2/3-cu)
\]
has positive increasing eigenfunction v with eigenvalue \(\rho\), \(v(1)=1\), and \(\|v-U\|_\infty<2\cdot10^{-9}\) for the frozen [three-piece certificate](../checks/cycle1_witness.json) at C, denoted U. The sign of the integration variable here is the displacement of the actual height.

Use the half-interval seed \(z\in(0,1/2)\) with target \(1/2\), score \(\min(1,2/3-1.933/6+1.933z)\), and initial potential \(f(z)=z^2\). The seed score is in J and its sum on target triples is at most two, since such triples must sum to \(1/2\) in real coordinates. A midpoint in the seed is a real midpoint.

For an old set in a torus with target t and width x from its score, use the two [height charts](cycle2_no_trim.md). The new physical coordinates are \((z,h)\), put \(u=h-1/2\), and write I for the inherited point. In the low chart \(I=z\) and \(-x(I)/2<u<0\). In the high chart \(I=t-2z\) and \(0<u<x(I)/4\). Require I in the old set and give the new point target vector \((t,1/2)\) for the construction and score \(y(u)\). Each chart uses a Haar-preserving substitution, so the operator above gives exactly the integral of any function of the outgoing score. The heights lie in \((0,3/4)\). A target triple of heights summing to \(1/2\) consists of three lows whose old scores sum to more than two. At the other possible sum \(3/2\) the raw affine scores sum to two. Also, an integer wrap \(h_p+h_q-2h_w=-1\) for a torus midpoint forces low endpoints and high middle. Then \(I_p+I_q+I_w=t\) and the strict width inequalities give old score sum above two. This excludes the negative wrap.

## 2. A bounded perspective potential

Use the low and high parameters
\[
 (A_-,T_-)=(25/9,1/5),\qquad (A_+,T_+)=(2,1/10).
\]
Define the convex function \(g\) separately on either side of zero, with value zero at zero, by
\[
 g(u)= A_\pm\begin{cases}
 |u|^2 & |u|\le T_\pm,\\
 T_\pm(2|u|-T_\pm)& |u|\ge T_\pm .
 \end{cases}
\]
Its derivative is continuous. For \(0\le z\le1\) let \(G(u,z)=(1-z/2)g(u/(1-z/2))\). This is jointly convex since averaging two positive denominators weights their arguments proportionally to the denominators before applying convexity. Also
\[
 G_z(u,z)=\tfrac12 A_\pm\min(|u|/(1-z/2),T_\pm)^2\ge0.
\]
Set \(\epsilon=10^{-5},\ H=9/100,\ S=H+1/4+g(1/2)/2+\epsilon=.43001\), and
\[
 f'(z,h)=\frac{H+u+G(u,f(I))+\epsilon h^2}{S}.
\]
Then \(0\le f'\le1\). Indeed \(u+g(u)\ge-H\) by the minimum on the negative side at \(-9/50\). The maximum of \(u+G(u,1)\) occurs at an endpoint of \([-1/2,1/4]\), giving either zero by \(g(-1)=1\), or \(1/4+g(1/2)/2\).

Each point p has an associated diagonal torus covering \(\Phi_p\) and nonnegative weights \(b_i(p)\) satisfying on every midpoint \(p+q=2w\)
\[
 f(p)+f(q)-2f(w)\ge
     \sum_i b_i(p)\|\Phi_p(p-q)_i\|_{\mathbb T}^2.                 \tag{1}
\]
Here \(\|x\|_{\mathbb T}\) is distance to the nearest integer. Start with identity and weight \(b_*=10^{-18}\). Use identity on the new height and the old \(\Phi_{I_p}\) on old coordinates multiplied by one for a low p and two for a high p. Thus the old covered distances in a same-chart comparison agree exactly with the inherited ones. Different signs have the same torus norm. Append weight \(b_*\) on the new height, and multiply the inherited weights by
\[
 m(u_p)=\frac{.9999\, A_\pm}{2S}\min(|u_p|,T_\pm)^2 .
\]
This is at most \(1/4\), and at most \(4u_p^2\), so the old sum before multiplication is at most \(2b_*\).

To prove the induction put \(d=h_p-h_q,\ s=(u_p+u_q)/2\). At wrap \(+1\), the linear term gives one unit and \(2G(u_w,f(I_w))\le1\) by \(g(-1)=1,\ g(1/2)\le1\). The term \(\epsilon h^2\) gives at least \(\epsilon/2\), which pays the entire right side after division by S. At zero wrap in opposite charts \(2G(s,f(I_w))\le g(2s)\le g(u_p)+g(u_q)\), using monotonicity away from zero. The square term gives \(\epsilon d^2/2\), and \(|u_p|\le |d|\) ensures the right side is at most \(3b_*d^2\).

In the same chart with zero wrap the inherited triple is a midpoint. Write \(f_a=f(I_a)\) for each of its values and let \(\mathcal D\) be the right side of (1) in inherited coordinates. By convexity followed by the derivative bound and induction,
\[
 G(u_p,f_p)+G(u_q,f_q)-2G(s,f_w)
 \ \ge\ \tfrac12 A_\pm\min(|s|,T_\pm)^2\mathcal D.
\]
If \(|d|\le2\epsilon |u_p|\), then \(|s|\ge(1-\epsilon)|u_p|\), and \((1-\epsilon)^2>.9999\), so the inherited part is paid. Otherwise its required normalized cost is at most \(2b_*u_p^2<b_*d^2/(2\epsilon^2)\), and \(\epsilon d^2/(2S)\) pays this and the height weight. These arguments use no other point's covering to bound the right side at p. In particular (1) does not require the coverings at p and q to be equal.

## 3. A deterministic ellipsoid on almost all the chains

Use the probability transition from width x
\[
 P_x(du)=\frac{v(y(u))}{\rho v(x)}\,du,\qquad -x/2<u<x/4.
\]
Then \(x'=y(u)\). Write \(Z(u)=-\log m(u)\). The exact calculation below proves that a bounded nonnegative function a on J satisfies
\[
 \int_{-x/2}^{x/4}[v(y(u))Z(u)+a(y(u))]\,du
          \le \rho(3.37v(x)+a(x))                                  \tag{2}
\]
for every x. With \(B=a/v\), the conditional expectation of \(Z(u)+B(x')-B(x)\) is therefore at most \(D_*=3.37\). Its conditional second moment is uniformly bounded because v is bounded above and below on J, B is bounded, and \(\log^2|u|\) is integrable at zero.

Over j steps, subtract the conditional mean of each such increment to form martingale differences. With probability \(1-O(j^{-1/3})\), every partial sum of these differences has magnitude at most \(j^{2/3}\). Indeed stop at the first violation or at j. Orthogonality of the stopped differences bounds the expected square at stopping by a constant times j. Subtracting any two prefix bounds and telescoping B now give, simultaneously for all suffixes of length l,
\[
 \sum_{\rm suffix} Z(u)\le D_*l+2j^{2/3}+2\|B\|_\infty .
\]
This estimate transfers to the normalized actual full-volume law. For a fixed starting seed, the unnormalized iterated height integral is exactly \(P\)-expectation times the factor \(\rho^j v(x_0)/v(x_j)\) inside the expectation, bounded above and below by constant multiples of \(\rho^j\). Integrating the seed gives the same relative error. The chart substitutions preserve Haar integrals also for functions of the entire inherited history.

Delete at most this exceptional fraction of each full leaf. Index coordinates by birth \(i=0,\ldots,j\), starting with the seed. Uniform deterministic weights below the weights in (1) are
\[
 b_* \exp[-D_*(j-i)-2j^{2/3}-2\|B\|_\infty].                     \tag{3}
\]
They have sum at most one. Negative log product per leaf is \(D_*j(j+1)/2+O(j^{5/3})\). The deletion does not affect the earlier induction, and can be performed after the final lift. The chart history, hence the covering, remains available at each point.

## 4. Finite checks for (2) and terminal volume

The [checker](../checks/cycle3_construction.py) uses exact rational arithmetic in Python's standard library. It imports polynomial operations from [cycle 1](../checks/cycle1_lower.py) and uses the frozen U and the cycle 2 error estimate. Here are the details of (2).

* Partition J into bins of length \(1/n,\ n=4096\), assigning the right endpoint of J to the last bin. Tabulate lower v at each left edge and upper v at each right edge from U with \(2\cdot10^{-9}\) allowance, rounding outward at scale \(10^{12}\). These estimates extend into each bin by monotonicity.
* For each input bin with upper endpoint \(i/n\), use the entire larger row with this width. For a nonnegative candidate step function a the integrand is nonnegative. Split each chart into cells in \(|u|\) of length \(1/(4n)\). Each row contains exactly 2i low and i high cells. Enclose the output y over a cell using \(C\pm e\). Use the maximum a over the intersected bins, and the upper v at the next grid point above the maximal y. The code checks that at most two adjacent bins are needed for a.
* For the t-th cell with positive upper distance \(z=t/(4n)\), the mean of Z is at most \(Z(z)+2/t\) on the corresponding side. Indeed the extra log from the unclipped distance has mean \(1+(t-1)\log(1-1/t)\le1/t\) before multiplying by two, and clipping can only reduce it. For \(t=1\) use the exact limiting integral. Entirely capped cells need no allowance. For each log of \(x\ge1\), extract powers of two to leave \(1\le y\le2\). Twice the first 16 terms of the odd-power series in \(w=(y-1)/(y+1)\), plus \(2w^{33}/(33(1-w^2))\), bounds \(\log y\) above. Round upward throughout.
* The integer array A defines a at scale \(10^{12}\). Twelve updates produce a candidate. The final step starts afresh from this nonnegative array and verifies the upper integrals divided by r, minus a, divided by the positive lower v in each bin. The maximum is below 3.37. No convergence of the updates is required.

For the leaf prefactor and law, \(K_C^{10}x^i\) for \(i=0,1,2,3\) are exact three-piece polynomials on J. Replacing C by c changes these functions uniformly by at most \(4e\). Indeed moving the integration endpoints in the output variable and changing the \(1/c\) factor cost at most \(1.5 e/(C-e)\) in sup operator norm, and each operator has norm at most \(3/4\). Telescope ten factors. Put \(P_0=.86686\). For the seed score \(\sigma\), let \(H_{\min}\) be the integrated lower bound on \(v(\sigma(z))\) from the piecewise primitive of U with error allowance and the exact clipped atom. The checker certifies
\[
 K_c^{10}1\ge dR^{10}v,\qquad d=P_0R/H_{\min}.
\]
This follows by Bernstein positivity of \(K_C^{10}1-dR^{10}U\) with the two errors subtracted. Applying \(K_c^{j-10}\) and integrating yields full volume at least \(P_0\rho^{j+1}\) for \(j\ge10\). After deletion it is at least \((P_0-o(1))\rho^{j+1}\).

For the width X immediately before the last unary lift in a full leaf with \(j\ge11\), check the polynomial differences \(K_C^{10}x^i-l_i K_C^{10}1\) and \(K_C^{10}1-K_C^{10}x^i/u_i\) with the same error allowance. Positive prefix integration gives
\[
 .77338\le EX\le.77341,\qquad
 .64711\le EX^2\le.64714,\qquad
 .57053\le EX^3\le.57056.                                      \tag{4}
\]
These are statements before the final lift and before deletion. All subsequent law comparisons with the deleted leaf use total variation.

## 5. Binary gains with three input moments

Give the final height of each leaf raw score \(2-8h/3\) instead of its clipped unary score. This changes neither membership nor deletion, since the last outgoing clipped score is still used in Section 3 when defining the exceptional histories. The raw score lies in \([0,2]\) and sums to two on target triples. At a binary join take the product of two child blocks, product target, and width equal to the average of the two raw scores clipped above at one. This width satisfies the target cap by addition. Apply a height lift with both strips of distance below \(\eta=1/D\) from the seam removed, where D is the eventual dimension. Again use the raw outgoing score. Each output volume equals the product volume times \(3EX/4\) up to an additive loss in this multiplier of at most \(2\eta\), where X is the incoming width. The untrimmed normalized raw score law at that node is \(2/3+A U_0\), where A has the size-biased law of X and \(U_0\) is an independent uniform on \([-2/3,4/3]\). This follows directly by the two Haar substitutions and the change of variables from h.

For independent child draws with fixed biased widths a,b, the untrimmed expected next width is \(f(a,b)=E\min(1,2/3+(aU_0+bV_0)/2)\) with independent copies. Direct integration on the rectangle gives
\[
 6ab f(a,b)=4ab+ab(a+b)-
 \left[(z+a+b)_+^3-(z+a)_+^3-(z+b)_+^3\right],\quad
 z=-(1+a+b)/3 .
\]
At the first join \(a+b\ge1/2\). Dropping the last two positive contributions gives the lower bound
\[
 f(a,b)\ge 2/3+(a+b)/6-(2a+2b-1)^3/(162ab).
\]
Let \(m,M,s,S_2,t,T\) denote the lower and upper bounds in the three pairs of (4). Undo size bias separately for each child. A lower bound for the first mean is
\[
 2/3+\frac{s}{3M}
 -\frac{8(2T+6MS_2)-12(2s+2m^2)+12M-1}{162m^2}
 >.82635.
\]
The numerator is an upper bound for the nonnegative cubic expectation under the two original laws. This works for unequal leaf depths. Deletions in the two leaves change this mean by \(o(1)\), so the strict lower bound remains valid for large D.

For every subsequent level use the harmonic minorant (earlier working note)
\[
 f(a,b)\ge 5/6-(1/a+1/b-2)/64 .
\]
To check it, write \(s'=a+b,p'=ab\). The sufficient inequality after dropping the same two terms is \(27p'(s'-1)+(81/32)(s'-2p')-(2s'-1)_+^3\ge0\). Up to \(s'=19/16\), substitute the upper bound \(p'\le s'^2/4\) because the coefficient is nonpositive. On the intervals split at \(1/2\), the cubic Bernstein coefficients given in the cited proof are nonnegative. Above \(19/16\) substitute \(p'\ge s'-1\), leaving \(8(2-s')(s'-23/16)^2\). A child with mean input width at least t thus gives \(E(1/A)\le1/t\) under size bias. Two such children guarantee a next mean at least \(\psi(t)=5/6-(1/t-1)/32\), up to \(O(\eta)\) for their local trims because the input means are bounded below. This estimate uses the actual child input laws, so errors need not be iterated through all preceding levels. The strict inequalities \(\psi(.82635)>.8267,\ \psi(.8267)>.8267\) close the induction.

Use q leaves divided into perfect subtrees by the binary expansion of q, then join their roots in any order. Depth above a leaf is \(O(\log q)\). The \(O(\log q)\) irregular joins still have gains bounded away from zero by the same harmonic bound using input means at least .77. A leaf entering such a join has untrimmed input mean above .773 by (4), and its final deletion changes its normalized output law by \(o(1)\). In the perfect subtrees the first joins and all other joins each number \(q/2+O(\log q)\). By \(G_*=.61989<(3/4)\sqrt{.82635\cdot.8267}\), the combined gain is at least \(G_*^{q-1}\exp(-O(\log q))\) for large D.

For the binary potential use \(f'=\eta h^2+(\eta^3/16)(f_1+f_2)\) on inherited points. It lies in \([0,1]\). Multiply both input weight lists by \(\eta^3/16\), add the height weight \(\eta/4\), and use the same chart-dependent doubling rule as before. Weight sums stay at most one. In a mixed zero-wrap triple, \(|d|\ge2\eta\), so after paying the height cost, \(\eta d^2/2-\eta d^2/4=\eta d^2/4\) is available from the square term. This is at least \(\eta^3\), sufficient for the possible inherited negative defect \(4\eta^3/16\) and old weighted norm at most \(2\eta^3/64\). Positive wrap has at least \(\eta/2\) additional surplus. The same-chart case follows by the exact inherited distance identity. This proves (1) for the full tree.

## 6. All dimensions and transfer

Let \(\lambda=-\log\rho,\ \beta=.07645\). The checker verifies \(-\log(P_0G_*/R)<\beta\). Take
\[
 j=\lfloor\sqrt{2\beta D/D_*}\rfloor,\qquad
 D+1=q(j+2)+r_D,\quad 0\le r_D<j+2.
\]
Eventually \(r_D<q\), since \(j^2/D\to2\beta/D_*<1\). Use \(r_D\) leaves with \(j+1\) unary lifts and the rest with j, then \(q-1\) binary joins. The dimension is D. Let V be the final volume and W the geometric mean of the deterministic weights. We have
\[
 -\log V\le\lambda D+\beta D/j+o(\sqrt D),\qquad
 -\log W\le D_*j/2+o(\sqrt D).
\]
The first estimate follows from the leaf bounds and join gain, with \(q=D/j+O(1)\). For the second, sum (3) in negative logarithms over all leaves and divide by D. The uniform \(O(j^{2/3})\) per-coordinate error is \(o(\sqrt D)\). The binary costs add only \(O((\log D)^2)\) per coordinate, including the new weights.

There are at most \(2^D\) possible diagonal coverings, since each node contributes just a high or low choice. Each is surjective and sends Haar measure to Haar measure. Any midpoint in a potential interval of width w has its covered endpoint difference in the deterministic ellipsoid of squared weighted radius \(2w\) under at least one of these coverings. The ellipsoid has Haar measure at most \((4\pi\mathrm e w/(DW))^{D/2}\) by the real Gaussian integral in nearest representatives. Take \(w=DW N^{-2/D}/(64\pi\mathrm e)\). A union bound over the coverings and positive integer differences below N has total at most \(2^{-D}\), so a Haar slope can avoid all forbidden covered differences. Among at most \(1+1/w\) potential intervals one contains volume at least \(V/(1+1/w)\). A random translation of that slope sequence gives at least \(NV/(1+1/w)\) points on some translate. Any nonconstant progression there would violate (1) and slope avoidance.

Consequently
\[
 \log(N/r_3(N))\le\lambda D+2L/D+\sqrt{2\beta D_*D}+o(\sqrt D).
\]
With D nearest \(\sqrt{2L/\lambda}\), the leading rounding error is \(O(1/D)\). The secondary coefficient is at most \(\sqrt{2\beta D_*}(2/\lambda)^{1/4}<.994\) by the exact arithmetic check.

**Uniform odd torsion corollary.** For odd \(m\ge3\), uniformly as \(D\to\infty\),
\[
 r_3((\mathbb Z/m)^D)\ \ge\ m^{D-2}\rho^D
      \exp[-(1.016+o(1))\sqrt D].
\]
Take instead \(j=\lfloor\sqrt{\beta D/D_*}\rfloor\) and distribute the two adjacent depths as above. The same volume bound holds. The smallest deterministic weight \(w_{\min}\) is at least \(\exp(-D_*j-o(\sqrt D))\) by (3) and the binary cost bound. Use a potential band of width \(w_{\min}/(4m^2)\) and average translations of the embedded m-torsion grid. Any nonzero endpoint difference has squared weighted distance at least \(w_{\min}/m^2\) under every possible covering because each doubling is invertible on that grid. A nonconstant midpoint in odd torsion has nonzero endpoint difference. Thus the band guarantees a free subset of cardinality at least \(m^D V/(1+4m^2/w_{\min})\), as required since \(2\sqrt{\beta D_*}<1.016\).

Run `python -B cycle3_construction.py` from this directory. The checker uses integer, rational and Bernstein bounds. It additionally exercises 5,520 same-chart, 7,000 mixed and 3,500 positive-wrap configurations. A deliberately incorrect constant inherited multiplier fails on 112 configurations. A proposed tighter bound of 3.35 for the specific drift certificate also fails. The martingale argument, variable coverings, geometric induction, binary propagation and asymptotic transfer are analytic. The optional scan (earlier working note) is a discovery experiment only, using an approximate proxy for the response and numerical sampling. No theorem relies on that proxy.
