# Improving the displacement in the two-state tower

13 December 2026. Computer-assisted working theorem for the construction side of [Erdős #142](https://www.erdosproblems.com/142). The [formal statement](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/142.lean) asks for a relative asymptotic equivalent. That question is still open here. The leading gain below is small but exceeds the **upper** rate certified for a specific prior model.

## Statement and scope

Use natural logarithms. Set \(\lambda=.58050965928\), \(A_*=-\ln\lambda\), \(L_N=\ln N\). For every sufficiently large integer \(N\),
\[
 \ln(N/r_3(N))\le \sqrt{8A_* L_N}+13.57 L_N^{1/4}+O(\ln L_N),
 \qquad \sqrt{8A_*}<2.08585491039.
\]
The corresponding leading coefficient with both logarithms in base two is below \(2.50536707434\). This improves the old fixed tower's growth rate, whose certified ceiling is \(.58050965873\). Its associated natural-log coefficient exceeds \(2.08585491219\). Neither that ceiling nor this comparison bounds arbitrary constructions. No priority claim or finite crossover claim is intended.

We rely on the geometry of Deldor14, the parameters and witness of Danil Pokulevskii (555tery), and the table of Donahue et al. in [the pinned dossier](https://github.com/0thernes/erdos-142-frontier-dossier/tree/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/tower_envelope). See the [source replay](../audits/frontier_review.md) and [quantitative transfer](frontier_tower_transfer.md) for the old table and transfer lemmas. The new steps here are a change of displacement, a certified gain for its transition operator and a short sum of iterated corrections to the witness.

## 1. The change of displacement

Use the old parameters and operator from the two-state model (earlier working note), §§1–2. For clarity let
\[
 a=.673114,\quad k=4679/16384,\quad r=k+1/256,\quad b=a/(2k),\quad g=b-2a,
 \qquad(e,h,c,d)=10^{-6}(-1711,1723,916,-26).
\]
For \(s\in[-3/8,5/8]\), \(t\in[-5/4,3/4]\), let \(C=et+b(s-k)\). The old displacement \(v\) equals \(gs+et\) up to \(s=1/4\), then \(C\) to \(k\), then \(et+256(s-k)(ht+cr+d)\) to \(r\), then \((e+h)t+cs+d\). For \(s\ge1/4\) we have \(v\le C\).

Put \(\ell=.00081\), \(u=.00084\). For \(s\ge1/4\) use
\[
             v'=\min\{C,\ \max\{\ell s,\ \min\{us,v\}\}\}.
\]
Keep \(v'=v\) below that strip. Denote the old operator by \(T\) and the new one by \(P\). Both have integrals of the form
\[
 \frac1{2a}\int_A^B f(z,s)\,dz+\frac1{4a}\int_E^D f(z,-2s)\,dz
\]
with \(A=v-a/3,\ B=A+2a(1/2+\min(0,s)),\ D=-2A,\ E=D-4a\min(1/4,\max(0,s))\) and \(v'\) substituted in \(P\).

The new angular offset \(p'=(v'-gs-et)/(2a)\) is a minimum or maximum of the corresponding offsets for \(C,\ell s,us,v\). The first is \(s-1/4\), and both linear candidates give positive offsets below \(1/4\) on this strip by their corner values. Thus \(0\le p'\le(s-1/4)_+\) and \(p'<1/4\). Each offset is 2-Lipschitz in the sup norm there, and \(p'=0\) at the left boundary. All state updates in terms of the legal angular coordinate are unchanged. Where the displacement changes on \([1/4,k]\), \(v=C>\ell s\), so \(|v|\le .0022\). On \([k,5/8]\) this bound follows at the old piece corners. Therefore whenever there is a change, the full segment from \(v\) to \(v'\) lies in \([-.0022,.0022]\). All four resulting endpoints remain in the state interval, since they are within .005 of \(-a/3\) or \(2a/3\). Elsewhere original legality applies.

## 2. Lower bound on the gain

Normalize the original bilinear witness \(f\) by \(10^{10}\). Let \(G\) be this function plus the original step correction, field 6 of each table row divided by \(10^{13}\), using zero-based numbering. The source enclosure and exact replay give
\[
 0<\inf G\le G\le1,\qquad TG\ge\rho G,\quad \rho=.58050965794.
\]
The step correction has absolute value at most \(23/10^{10}\). On \(s\ge1/4\), denote \(A_0=-a/3,\ B_0=2a/3\), and view the operator at a point as a function of displacement \(z\). Its derivative applied to \(f\) is
\[
 J(z)=\frac{f(B_0+z,s)-f(A_0+z,s)+f(A_0-2z,-2s)-f(B_0-2z,-2s)}{2a}.
\]
The verifier checks \(.002744s\le J(0)\le .002746s\) for \(s=i/128\), \(32\le i\le80\). These include every child row knot for either child ordinate. Affine interpolation gives the bounds in between. It checks on every intersecting grid cell that the slopes in the first variable within .005 of \(A_0\) belong to \([1.477,1.503]\), and those near \(B_0\) to \([-.00002,0]\). Hence
\[
                  -3.36\le J'(z)\le-3.28
\]
almost everywhere for \(|z|\le.0022\), by differentiating all four terms. For \(G\) the derivative of the operator differs from \(J\) by at most \(4\cdot23/(2a\,10^{10})\) almost everywhere. The integral primitives are absolutely continuous even at jumps of the step correction.

Now \(J(\ell s)\) exceeds this error and \(J(us)\) is below its negative. The derivative for \(G\) is therefore at least \(3.28(\ell s-z)\) when \(z<\ell s\), and at most \(-3.28(z-us)\) when \(z>us\), within the stated range. Integrating between old and new displacements, and writing \(x_+=\max(x,0)\), gives
\[
 PG-TG\ge H,\quad
 H=1.64\left((v-us)_+^2+(\ell s-v)_+^2-(\ell s-C)_+^2\right)
 \quad(s\ge1/4).
\]
Set \(H=0\) elsewhere. For the unchanged case \(C<\ell s\) with \(v=C\), the two terms cancel exactly. In general \(C\ge v\) and \(0\le H\le .00002\) by the displacement bounds at changed points.

## 3. Transporting the gain

Let \(W=G+\sum_{j=0}^{3}\lambda^{-j-1}P^jH\). The row mass is at most \(3/4\), hence \(0\le W-G<.00025\). By cancellation,
\[
 PW-\lambda W\ \ge\ \lambda^{-4}P^4 H-(\lambda-\rho)G.
\]
For trim \(\epsilon=10^{-13}\) the operator \(P_\epsilon\) removes at most \(4\epsilon\) of angular measure in one row. The [rational checker](../checks/cycle4_geometry.py) gives, uniformly in the state,
\[
 \lambda^{-4}P^4 H-(\lambda-\rho)G-4\epsilon\sup W
 \ >\ 1.5\cdot10^{-12}.
\]
The following details specify its lower enclosure.

1. Partition the first state interval into 2048 uniform cells \([x,y]\), half-open except at the last right endpoint. Keep all \(t\) in each cell. Below \(1/4\) bound \(v'\) between \(gy+e(3/4)\) and \(gx+e(-5/4)\). Above it use the lower bound \(\min\{b(x-k)+e(3/4),\ell x\}\) and upper bound \(\min\{b(y-k)+e(-5/4),uy\}\). These imply common child intervals by taking upper left endpoints and lower right endpoints, using \(x\) in both width formulas. Treat reversed intervals as empty.
2. To bound \(PH\), use only branches whose common interval contains \([k-1/512,r]\). For these, bound the integral of \(H\) over that interval with child second coordinate in \([x,y]\) or \([-2y,-2x]\). In each case evaluate the affine functions \(v,C\) at the midpoint of that ordinate interval. Add or subtract \(|e|\) times its half-width for upper or lower bounds, since \(|e+h|\le |e|\). On each side of \(k\), integrate the positive-part squares using the affine endpoint formula \(((z_1)_+^3-(z_0)_+^3)/(3(z_1-z_0))\) for the mean, with its continuous extension at equality. Use the lower \(v\) for the high excess, the upper \(v\) for the low deficit, and the lower \(C\) for the subtracted cap correction. The last two terms cancel below \(k\). Above it replace a negative lower estimate for their combined integral by zero. All omitted contributions are nonnegative.
3. Round the lower values down to multiples of \(10^{-18}\). Apply three more integrations of the resulting nonnegative step functions on the common child intervals, using exact prefix sums and fractional endpoints, rounding down after each step. Bound \(G\) above on each coarse cell by the maximum of its original band bounds. Test the displayed inequality on each cell with the explicit upper bound on \(W-G\) from the four-term sum. The minimum post-trim margin is about \(1.57731\cdot10^{-12}\).

This proves \(P_\epsilon W\ge\lambda W\). The two-row volume exceeds \(.714\,\lambda^2 W\) by the original band maxima, using the left endpoint bound \((1/2+\min(s,1/4)-4\epsilon)/3\). Since \(W(0,0)\ge G(0,0)>.6655\), every trimmed block of depth \(m\ge2\) has root volume at least \(.475\,\lambda^m\).

## 4. Transfer and replay

Apply §§2–3 of the [quantitative transfer](frontier_tower_transfer.md) with \(p'\), \(\epsilon=10^{-13}\), \(\theta=\epsilon^2/100=10^{-28}\) and rate \(\lambda\). All midpoint, target exclusion and covering hypotheses there use only the offset bounds, its Lipschitz constant, the same state updates and the fixed trim. The scalar inequalities still hold since \(9/(1-16\theta)<18\), \(4\epsilon^2/(72\theta)>5\), and \(2\theta/(1-\theta)<.021\epsilon^2\). The fourth-root coefficient is at most \(\sqrt{2(-\ln .475)\,28\ln 10}\,(2/A_*)^{1/4}<13.57\), as claimed.

First follow the [original replay instructions](../audits/frontier_review.md) to establish the nodal and interpolation certificate. Then in the erdos142 directory run

~~~powershell
python -I -B cycle4_geometry.py .replay_9a79fe57
~~~

The checker pins both data hashes, evaluates the displacement and transport bounds with rational arithmetic, and encloses the logarithms using the odd power series for twice the inverse hyperbolic tangent with a geometric tail bound. It relies on the separate source replay for the old residual enclosures. It does not formalize the analytic proof.
