# Global switching bound for affine height scores

12 December 2026. Internally proved and independently checked. The finite inequalities are certified by [cycle2_lower.py](../checks/cycle2_lower.py), which uses [cycle1_lower.py](../checks/cycle1_lower.py). Run `python -B cycle2_lower.py` in this directory. The files with suffixes scan and drift are floating-point discovery experiments only.

## Result

For \(h=2/3,\ x\in[0,1],\ -4/3\le s\le 8/3\), put
\[
 K_s g(x)=\int_{-x/4}^{x/2}g(\min(1,h+st))\,dt.
\]
These are precisely the slopes giving nonnegative unclipped scores over the full height domain with this intercept. Let \(C=1.590885030788,\ e=10^{-11},\ r=0.580042914029400614526782\).

There is a unique maximizing stationary slope \(c\in(C-e,C+e)\) with growth rate \(\rho\) satisfying
\[
 r<\rho<0.580042914029400616.
\]
For every \(n\ge1\) and every predetermined slope schedule in the displayed domain,
\[
 \|K_{s_1}\cdots K_{s_n}1\|_\infty
 \le C_0 \rho^n \exp\left(-.001\sum_{j=1}^n(\max(0,s_j)-c)^2\right)
\]
with an absolute \(C_0\). Hence even the joint spectral radius on this full interval has at most \(2\cdot10^{-18}\) room above the [fixed positive-trim rate](cycle1_lower.md). The [new geometric induction](cycle2_no_trim.md) attains the exact stationary rate with a secondary loss. See the independent audit (earlier working note). The statement controls growth of torus volume in this particular family. It leaves open source-dependent profiles, other intercepts, other support geometries, and alternative ways of using the selected volume.

The earlier curvature argument (earlier working note) covered \([19/12,5/3]\). Here the main changes are an integrated curvature estimate on the previous transfer row, three distinct drift budgets combined by weighted Cauchy inequalities, and an elementary reduction of negative slopes. A uniform curvature loss of the required size fails on individual inputs near zero. The estimates below apply to actual mixtures of rows.

## 1. Negative slopes

Consider any suffix \(g\) of nonnegative slopes applied to 1. It is nonnegative, increasing in the weak sense, and \(g(1)\le 2.5g(h)\). Indeed for \(f=K_tg,\ t\ge0\),
\[
 g(h)/2\le f'(x)
 =g(\min(1,h+tx/2))/2+g(h-tx/4)/4
 \le g(1)/2+g(h)/4 .
\]
Thus \(f(h)\ge hg(h)/2\) and \(f(1)-f(h)\le(1-h)1.5g(h)\), proving induction from the constant suffix. In particular the derivative of any nonempty suffix lies in \([m,3m]\) for some \(m>0\). For \(a\in[0,4/3]\) the loss below \(f(h)\) on the positive half of the integral defining \(K_{-a}f\) is at least \(ma x^2/8\), while the gain on the negative half is at most \(3ma x^2/32\). Consequently \(K_{-a}f\le K_0 f\), also true for a constant suffix. Replace negative slopes by zero starting from the right and use positivity. In what follows all slopes are nonnegative.

## 2. Stationary data on a narrow interval

Work first on \(J=[1/4,1]\). All kernels with \(|t-C|\le e\) preserve this domain in the sense of output scores. Here is an elementary eigenfunction construction. Write \(K=K_t\). For every nonnegative continuous \(g\) and \(x\in J\),
\[
 .0001(Kg)(1)\le(K^3g)(x)\le(.75)^2(Kg)(1).
\]
For the lower bound the first row integrates over \([.7,.8]\) with density \(1/t\), and every second row from that interval puts mass at least \(.7/2-1/(3t)>.1\) at one. For the upper bound \(Kg\) is increasing and \(K1\le.75\). With \(h_j=K^j1\), let \(R_j=h_{j+1}/h_j\). The successive ranges of \(R_j\) are nested by averaging, with lower endpoint at least \(.75/4\). Also \(R_{j+3}\) averages \(R_j\) under rows of \(K^3\) tilted by \(h_j\). The preceding comparison gives each such row a common component of mass at least \(.0001\) from the row of \(K\) at one tilted by \(h_j\). Thus oscillations decay geometrically every three steps. The ratios converge uniformly to some \(\rho_t>0\), with summable errors. Consequently \(h_j/h_j(1)\) converges uniformly to a strictly positive continuous \(v_t\), by multiplying the ratios \(R_i(x)/R_i(1)\) whose log deviations from zero are summable. Passing to the limit gives \(K_t v_t=\rho_t v_t\). Extend to \([0,1]\) by the eigenidentity, since every output lies in \(J\). The integral formula gives \(v_t(0)=0\), \(v_t>0\) off zero, and \(v_t\) increasing. On \(J\) the positive eigenvalue controls powers by comparison with \(v_t\).

The exact three-piece comparisons of [cycle 1](cycle1_lower.md) give
\[
 r<\rho_C<r+5\cdot10^{-25},\qquad
 r-25\cdot10^{-25}<\rho_{C\pm e}<r-10\cdot10^{-25}.
\]
We recall the needed continuity and derivative argument. At any reference \(t\), the tilted rows \(P_t=K_t(v_t\,\cdot)/(\rho_t v_t)\) on \(J\) are probability restrictions of one weighted measure to nested intervals. Each dominates \(v_t(1/4)\) times the smallest row. Oscillations therefore contract, and the dual iteration on probability measures contracts total variation. Its invariant law \(\pi_t\) gives a left eigenmeasure \(\nu_t=\pi_t/v_t\). The moving endpoints and \(1/t\) give operator norm Lipschitz continuity on this slope interval. The ratios \(K_u v_t/(\rho_t v_t)\) converge uniformly to one and bound \(\rho_u/\rho_t\) between their extrema. The normalized rows \(K_u(v_t\,\cdot)/K_u v_t\) still have a uniform common mass near \(t\). Applying the eigenidentity to \(v_u/v_t\) and subtracting the extreme values gives oscillation tending to zero relative to the maximum, hence \(v_u\to v_t\) uniformly by normalization. Now
\[
 (\rho_u-\rho_t)\nu_t(v_u)=\nu_t((K_u-K_t)v_u).
\]
After division by \(u-t\), the operator Lipschitz estimate permits replacing the right-hand \(v_u\) by \(v_t\) with vanishing error. Endpoint differentiation on this fixed continuous function gives \(\rho_t'=\nu_t((\partial_t K_t)v_t)\). An interior maximizer \(c\) therefore exists with derivative zero. Write \(v=v_c,\ \rho=\rho_c,\ P=P_c,\ \pi=\pi_c\).

### Error bounds used in the checker

Let \(u\) denote the proposed three-piece certificate at \(C\). It has \(0.2<u<1.1,\ |u(1)-1|<10^{-20}\) and \(r u<K_Cu<(r+5\cdot10^{-25})u\). For any \(t\) in the narrow interval,
\[
 \|K_tu-K_Cu\|_\infty\le1.1e,\qquad
 1-10^{-10}<K_tu/(ru)<1+10^{-10}.
\]
The first bound follows from the symmetric interval-length difference in the integral after changing variables, at most \((3/4)x|t-C|\), plus the prefactor change, for a total at most \(1.5(1.1)e/(C-e)\). In particular \(|\rho_t-r|<6\cdot10^{-11}\). The rows \(K_t(u\,\cdot)/K_tu\) have common mass at least \((K_tu)(1/4)/(K_tu)(1)>.17\). For \(w=v_t/u\), subtraction of the eigenidentity at the extrema, or along sequences approaching them, gives
\[
 (1-10^{-10})\operatorname{osc} w
 \le .83(1+10^{-10})\operatorname{osc} w+2\cdot10^{-10}\sup w.
\]
It follows that \(\|v_t-u\|_{J}<1.6\cdot10^{-9}\). For a sharper rate comparison, use the left eigenmeasure identity at \(c\) with \(u\) there replaced by the slope \(C\). The linear term on \(v_c\) vanishes. For the fixed \(v_c\), \(\partial_t K_t v_c\) has Lipschitz constant at most 4 throughout the narrow interval by the endpoint formula below, \(0\le v_c\le1\), and \(\operatorname{Lip}v_c\le .75/\rho<1.3\). The substitution of \(v_C-v_c\) costs at most \(1.1e(3.2\cdot10^{-9})\) in the numerator per unit mass of the left measure. Since \(v_C>.19\) on \(J\), this proves \(|\rho_C-\rho|<(2e^2+1.1e(3.2\cdot10^{-9}))/.19\), sufficient for the stated upper endpoint.

For \(z\ge0\) write
\[
 M_g(z)=\int_{-1/4}^{1/2}g(\min(1,h+zt))\,dt,\qquad
 B_g(z)=g(\min(1,h+z/2))/2+g(h-z/4)/4 .
\]
Thus \(K_s g(x)=x M_g(sx)\), \((zM_g)'=B_g\) for continuous \(g\), and \(\partial_s K_sg=(xB_g(sx)-K_sg)/s\) for \(s>0\). Set
\[
 F_0=(x B_v(cx)/\rho-v)/c,\qquad F_{k+1}=K_c F_k/\rho,\qquad f_k=F_k/v.
\]
On positive widths \(f_k=P^k f_0\) and \(\pi(f_0)=0\). Use \(\widehat v=K_Cu/r\), then define \(\widehat F_k\) by the same displayed formulas with \((C,r,\widehat v)\). On \([0,1]\),
\[
 |\widehat v-v|<2.4\cdot10^{-9}x,\qquad
 |\widehat F_k-F_k|<2\cdot10^{-8}x\quad(0\le k\le4)
\]
for \(x>0\), with equality zero at zero. For the first bound use the preceding error on \(J\), the kernel change bounded by \(1.1e x\), and the bound on \(|\rho-r|\). In the formula for \(F_0\), the error in \(B\) is at most \(.75(2.4\cdot10^{-9})+1.3(5/16)e\), giving error \(<4\cdot10^{-9}x\) in \(F_0\). Each further step changes an error \(Ex\) into at most \((1.3E+5\cdot10^{-10})x\) by the same kernel estimate since \(|\widehat F_k|\le1\), checked exactly. The checker proves by Bernstein comparison on each piece
\[
 |f_0|<.07,\quad |f_1|<.0181,\quad |f_2|<.00157,\quad
 |f_3|<.000056,\quad |f_4|<.000003.
\]
Specifically the polynomial margins against the hatted functions are \(>3\cdot10^{-8}x\). These bounds and \(v(1/4)>.19\) will be used below. For the tail, the stronger \(v(1/4)>.20\) follows from the polynomial test \(u(1/4)>.201\) and the bound on \(v-u\).

## 3. Averaging the curvature on the preceding row

For a current law \(\mu\) on widths weighted by \(v\) and normalized to probability \(\eta=v\mu/\mu(v)\), the next growth ratio relative to \(\rho\) at slope \(s\) is \(\eta(q_s)\), with \(q_s=K_s v/(\rho v)\). Exclude any initial mass at zero since it contributes nothing after the first lift. After at least one step, every such \(\eta\) is a mixture of laws
\[
 R_z(g)=M_{vg}(z)/M_v(z),\qquad 0\le z\le8/3,
\]
because each row is reweighted by its mass. The \(z=0\) law is the atom at \(h\).

Write \(D=s-c\). For each of the three ranges \(0\le s\le1,\ 1\le s\le c,\ c\le s\le8/3\), respectively, take weight \(w=.176,.145,.106\), using either choice at overlap. We show
\[
 \log\eta(q_s)\le D\eta(f_0)-w^2 D^2 . \tag{1}
\]
On \(z<h\), \(M_v\) is concave because the sampled arguments are at least \(1/2\), and \(v\) is concave above \(2/(3c)\) by \(\rho v'(x)=B_v(cx)\). For \(z>h\) the checker gives
\[
 -z^3M_v''(z)\ \ge\ W(z)=
 \begin{cases}
 .102&h<z\le1.60,\\
 .092&1.60<z\le2,\\
 .076&2<z\le2.4,\\
 .062&2.4<z\le8/3 .
 \end{cases}
\]
Indeed the expression on the left is \(2z B_v-2z M_v-z^2 B_v'\), with \(B_v'=-v'(h-z/4)/16\). The polynomial test uses \(\widehat v\) with margin \(10^{-5}\). The derivative error \(|\widehat v'-v'|<10^{-8}\) off the cuts follows from the derivative in \(x\) of \(K_Cu/r\), the uniform \(u-v\) bound on \(J\), and endpoint shifts. This more than covers the substitution error. The true \(M_v'\) is continuous across the clipping threshold and the second derivative estimates suffice by piecewise integration.

Let \(G(x)\) be a lower bound for \((K_cv+D\partial_c K_c v-K_s v)/D^2\). Set it to zero when \(x c_- \le h\), where \(c_-=1.59088,\ c_+=1.591\). Otherwise:

* For \(s\le c\), integrate the second derivative from \(\max(s,h/x)\) to \(c\). This gives the lower bound
\[
 .102\int_{\max(s,h/x)}^c (u-s)u^{-3}\,du/(c-s)^2 .
\]
As a function of \(s\) this is decreasing for \(s\ge h/x\), where it equals \(.102/(2c^2s)\). For \(s<h/x\) it is a positive affine numerator divided by \((c-s)^2\), and its derivative has sign given by a decreasing affine function. Its minimum on a closed subinterval occurs at an endpoint. For range one take the minimum at \(s=0,1\), and for range two at \(s=1,c\), using the limiting value at \(c\). Lower the integral endpoint \(c\) to \(c_-\) in the numerator and replace \(c\) by \(c_+\) in denominators as in the checker.
* For \(s\ge c\), the Taylor integral is bounded below by
\[
 \int_0^1(1-t) W(c_++(8/3-c_+)t)/(c_++(8/3-c_+)t)^3\,dt.
\]
Here \(x\le1\) and \(W\) is decreasing in the weak sense. Use right-endpoint lower sums for the factor multiplying \(1-t\) with 1000 equal cells.

Each of these \(G\) is nondecreasing in \(x\), by the integral or constant formula. Replace it by its left grid values at multiples of \(1/480\), clipping at one. The checker bounds \(M_v(z)\le .590\), and proves
\[
 \inf_z M_G(z)/(.581\cdot .590)\ \ge\
 .03114,\ .02127,\ .01125
\]
respectively, sufficient for the three \(w^2\) comparisons. To check the infimum, the numerator \(z M_G(z)\) is piecewise affine, so its quotient by \(z\) has extrema at endpoint crossings of grid knots and at the outer boundary. The first interval is constant after division, and the value at zero is at least its right limit by monotonicity of the step function. Integration against \(R_z\) cancels \(v\) in the denominator of \(G/(\rho v)\). Thus the loss is at least \(w^2D^2\) for every mixture. The inequality \(\log t\le t-1\) proves (1).

## 4. Lag estimates and exact mesh procedure

The update is \(Q_s\eta(g)=\eta(K_s(vg)/(\rho v))/\eta(q_s)\). Write \(E_s=Q_s\eta-\eta P\). For \(k=0,1,2,3\), subtract the two ratios, multiply by the common denominator, and use \(|\eta(f_{k+1})|\le m_{k+1}=\sup|f_{k+1}|\). This gives
\[
 \frac{|E_s(f_k)|}{|D|}\le
 \sup_{x>0}
 \frac{|M_{F_k}(sx)-M_{F_k}(cx)|+m_{k+1}|M_v(sx)-M_v(cx)|}
 {|D|M_v(sx)} .
\]
At \(D=0\) the drift is zero. The verified upper bounds on the displayed ratio, in units of \(10^{-9}\), are

| Range | \(k=0\) | \(k=1\) | \(k=2\) | \(k=3\) |
|---|---:|---:|---:|---:|
| \(0\) to \(1\) |14779246|1247180|46729|2857|
| \(1\) to \(c\) |10035389|978836|32296|2024|
| \(c\) to \(8/3\) |9020617|888360|28932|1675|

Here are reproducible details of the interval proof.

1. With \(a=2/(3C),\ b=4(h-a)/C,\ d=4(h-b)/C\), the hatted polynomials live on four pieces cut at \(d,a,b\). The extra cut below \(J\) comes from the preimage of \(b\). For a hatted function \(g\), the primitive difference \(p=zM_g\) has cuts \(Cd,h,Cb,4(h-d)\), from the same endpoint substitutions. Antiderivatives are joined continuously. Derivative bounds use \((zp'-p)/z^2\), mass bounds \(p/z\). Cancel exact vanishing powers on the initial piece.
2. On each grid cell of width \(1/240\), take every overlapping polynomial and bound its numerator at the center with coefficient rounding to multiples of \(10^{-40}\). The total rounding allowance \(10^{-20}\) dominates \(10^{-40}\sum_{i=0}^{35}3^i\). Add the derivative majorant of the rounded polynomial at the upper endpoint, using absolute coefficients, times half the width. The integer Horner recurrence in the checker accumulates this term with the same denominator as the center value. Divide by the extreme denominator powers and round outward in units \(10^{-9}\). This proves \(.5<M_v<.590\) after a \(10^{-7}\) error allowance.
3. For each pair of cells containing \(cx,sx\), the mean absolute hatted derivative between these arguments is bounded by the largest of the four averages including or excluding the two outer cells. Indeed the interior lengths are fixed and the quotient is monotone in either partial length with the other fixed. Adjacent or coincident cells require only the larger derivative bound. Multiply by a cell upper bound on \(x\), since the separation is \(|D|x\). The checker allows every compatible category via \(1.590884<c<1.590886\) and \(sx\le(8/3)x\).
4. Increase each resulting difference quotient by \(10^{-7}\). For \(s\le1\) the two hatted errors cost at most \(1.5(2\cdot10^{-8})/(c-1)\). For \(s\ge1\), the derivative formula \((B_g-M_g)/z\) bounds the error after multiplication by \(x\) by \(1.5(2\cdot10^{-8})\), since \(z\ge x\) throughout the segment. Finally divide by the cell lower bound for \(M_v(sx)\). Thus all ranges, including arbitrarily small displacements and widths, are covered.

For \(k\ge4\), bound \(|E_s(f_k)|\le3|D|\operatorname{osc}(f_k)\). When \(s<1\) this follows from the oscillation bound and \(c-1>.59\). Otherwise differentiate the ratio defining \(Q_s\eta\) along slopes at least one. Centering the test by its current expectation, the absolute derivative in the numerator is bounded by the integral of \(1.5x\operatorname{osc}(f_k)/(\rho v(x))\). The denominator is at least the integral of \(.5x/(\rho v(x))\). This proves the claim. After the first step all stationary rows lie in \(J\), with oscillation contraction at most .80 there. Hence
\[
 \sum_{k\ge4}\operatorname{osc}(f_k)\le6\cdot10^{-6}(1+1/.20)=36\cdot10^{-6}.
\]

## 5. Amortization

Write \(D_i=s_i-c,\ a_i=w_i|D_i|\), using the category weight of step \(i\). Let \(L_k\) be the maximum over categories of the drift bound divided by its weight, using the preceding tail divided by .106 from lag four on. The checker gives \(\sum L_k<.096\). For every initial tilted probability,
\[
 \eta_{j-1}(f_0)=\eta_0(P^{j-1} f_0)+
 \sum_{i<j}(\eta_i-\eta_{i-1}P)(f_{j-1-i}).
\]
The first term is summable in absolute value because \(\pi(f_0)=0\) and the stationary rows contract after the first step. Its contribution after multiplication by \(D_j\) is bounded uniformly. The double sum costs at most
\[
 \sum_{i<j}L_{j-1-i} a_i a_j/.106
 \le (.096/.106)\sum_i a_i^2 .
\]
Combine with (1) for all steps except the first, whose growth and lost penalty are uniformly bounded since \(M_v\) is bounded above and below. The net penalty exceeds \(.001\sum D_i^2\). This proves the claimed bound for the final \(v\)-weighted mass. To recover total mass, the last ordinary one-step volume factor is \(.75x\) and the corresponding final weighted factor is \(xM_v(sx)\ge .5x\). The initial \(v\)-mass is at most one. The reverse joint spectral radius inequality follows by taking the constant schedule \(c\) and testing its eigenfunction. Any different constant slope pays a strictly positive loss, proving uniqueness.

Deleting positive seam strips can only reduce the volume for the same predetermined score sequence. This closes a switching route to improving the coefficient by a substantial amount. It makes no assertion about selections whose scores depend on inherited points or about any upper bound for arbitrary progression-free sets.
