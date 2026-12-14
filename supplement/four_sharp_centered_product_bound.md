# Sharp product bound for fully occupied antipodal boxes, arbitrary radii and potentials

29 November 2026. This supersedes the earlier bound \((7/12)^d\) and the two-common-radii restriction in four_worker_centered_bounds.md (earlier working note). No claim is made for arbitrary supports or missing labels.

## 1. Theorem

For \(x\in\{0,1\}^d\), let \(R_{x,i}\in(0,1/4]\). Form the union of all \(2^d\) open boxes
\[
 T=\bigcup_x\left(x/2+\prod_{i=1}^d(-R_{x,i},R_{x,i})\right)
 \subset\mathbb T^d.
\]
Suppose a finite-valued \(F:T\to\mathbb R\) satisfies the strict four-point defect
\[
 F(z)+F(z+3h)>F(z+h)+F(z+2h)
\]
whenever the progression is contained in \(T\) and \(2h\ne0\). Then
\[
 \boxed{\mu(T)\le(5/9)^d.}
\]
Equality is attained by the Cartesian product of the two-arc circle construction (radii \(1/6\) and \(1/9\)). The upper bound allows arbitrary radii varying across all labels and coordinates and arbitrary finite-valued potentials, with no regularity, separability, or quadratic assumption. The hypothesis that every label is occupied is essential to the radius-cap argument.

## 2. New stronger pairwise obstruction

As proved in the earlier note, every radius is at most \(1/6\): if a box has radius above \(1/6\) along coordinate \(i\), its antipodal neighboring box is occupied. Along the corresponding coordinate line, the three points at offsets \(1/6,1/2,5/6\) lie in the support, and summing the defects of the three cyclic rotations of the period-three progression gives a contradiction. Nonzero doubled steps are present. This does not require positive lower bounds on the other radii beyond occupancy.

For distinct labels \(x,y\), let \(D=\{i:x_i\ne y_i\}\). The stronger necessary condition is
\[
 \boxed{\text{some }i\in D\text{ satisfies }R_{x,i}+R_{y,i}\le5/18.}\tag{1}
\]
The earlier centered-diagonal argument only gave \(\min_D R_{x,i}+\min_D R_{y,i}\le5/18\), and the two minima could occur in different coordinates. The new observation is that one may translate the diagonal independently in each coordinate.

Suppose instead the sum is greater than \(5/18\) in every differing coordinate. Fix such a coordinate and write \(r=R_{x,i},s=R_{y,i}\). Since both are at most \(1/6\), they must both exceed \(1/9\). Choose a real offset \(t_i\) in the intersection
\[
 (1/9-r,r-1/9)\ \cap\ (1/6-s,s-1/18).
\]
Both intervals are nonempty, and their cross endpoint inequalities follow from \(r+s>5/18\) (the other cross inequality only requires \(r+s>1/6\)). Then the three points \(t_i+k/9\) with \(k=-1,0,1\) are in the radius-\(r\) interval about zero; the three points for \(k=3,4,5\) are in the radius-\(s\) interval about \(1/2\). The coordinates are relative to the center \(x_i/2\); \(y_i/2\) is its antipode, regardless of which bit is zero. In each common coordinate use \(t_i=0\) and step zero.

Consequently the same six indices \(\{8,0,1,3,4,5\}\) on the translated nine-torsion diagonal all lie in the union of the two boxes. On this diagonal the three progressions (indices modulo nine)
\[
 (4,0,5,1),\quad(8,1,3,5),\quad(0,4,8,3)
\]
have steps \(5,2,4\), respectively, and their doubled steps are nonzero in the torus because \(D\ne\varnothing\). Each potential value appears once with each sign across their three defects. Summing the three asserted strict inequalities gives \(0>0\), a contradiction. This proves (1) with full open-boundary slack. It is independent of the numerical certificate search that found the translated diagonal.

## 3. Reduction of arbitrary radii by bipartite rounding

For each unordered pair \(x,y\), choose one witness coordinate \(i\in D\) from (1). Assign the pair as an edge of a graph \(G_i\) on all labels. Every edge in \(G_i\) has opposite \(i\)-th bits, so \(G_i\) is bipartite. In that graph all edge sums of radii are at most \(5/18\).

Raise each radius below \(1/9\) to \(1/9\). This cannot violate any chosen edge inequality: the other radius is at most \(1/6\), and \(1/9+1/6=5/18\). It can only increase the volume. Write the new radii as \(1/9+t_{x,i}/18\), \(t_{x,i}\in[0,1]\). Each assigned edge then has \(t_{x,i}+t_{y,i}\le1\).

For each coordinate \(i\), independently choose \(U_i\) uniformly in \([0,1]\). Round a label's radius to \(1/6\) (high) if either
* its \(i\)-th bit is zero and \(U_i<t_{x,i}\), or
* its \(i\)-th bit is one and \(U_i>1-t_{x,i}\);
otherwise round to \(1/9\) (low).
The probability of a high radius is exactly \(t_{x,i}\), so the expected rounded radius equals the raised radius. No edge of \(G_i\) has both endpoints high: that would require \(U_i<t_{x,i}\) and \(U_i>1-t_{y,i}\) with \(t_{x,i}+t_{y,i}\le1\). The independence between coordinates gives equality of expected rounded volume and raised volume, because each summand in the volume is a product over coordinates.

This is elementary bipartite stable-set rounding, not an assumption that the rounded supports admit potentials. They are only used as an upper-bound relaxation. Every rounded configuration retains the chosen pairwise witness condition: for any distinct \(x,y\), at least one differing coordinate is low for one of them.

## 4. Binomial moment bound after rounding

Let \(H_x\) be the high-coordinate set of a rounded label. For each subset \(S\subseteq[d]\), fixing the bits outside \(S\) defines a face. At most one vertex of each face has \(S\subseteq H_x\). Otherwise two such vertices would differ on a nonempty subset of \(S\) where both are high, contradicting the witness condition. Therefore
\[
 \#\{x:S\subseteq H_x\}\le 2^{d-|S|}.
\]
As the boxes are disjoint (radii at most \(1/4\), open boundaries), their total measure is \(2^d\sum_x\prod_i R_{x,i}\). For every rounded configuration,
\[
 \begin{aligned}
 \mu(T_{\rm round})
 &=2^d\sum_{S\subseteq[d]}(1/9)^{d-|S|}(1/18)^{|S|}
        \#\{x:S\subseteq H_x\}\\
 &\le 2^d\sum_S(2/9)^{d-|S|}(1/18)^{|S|}
  =[2(2/9+1/18)]^d=(5/9)^d.
 \end{aligned}
\]
Taking expectations proves the same upper bound for the raised radii and hence for the original support. The product of the explicit two-circle arcs with its summed potential attains equality, as proved in [four-term-lower-bound.md](four-term-lower-bound.md). This completes the analytic theorem for all dimensions, arbitrary finite-valued potentials and continuously varying radii.

## 5. Further scope: quadratic potentials and missing labels

There is also a direct reason why allowing label-dependent non-diagonal quadratic forms cannot circumvent the old diagonal-quadratic search. For two labels \(x,y\), their open offset boxes intersect at the origin. If their local potentials \(f_x,f_y\) are differentiable, the progression with alternating labels \(x,y,x,y\) and offsets \(u,u+tv,u+2tv,u+3tv\) exists for small \(t\) of both signs whenever \(u\) is in the common interior. Its defect at \(t=0\) is zero and its derivative there is \(2(\nabla f_y(u)-\nabla f_x(u))\cdot v\). Strict positivity for both signs implies equality of gradients on the intersection. In the quadratic case this forces the same symmetric quadratic matrix and linear coefficient on every label. Same-label progressions force that quadratic matrix to be positive definite. Reflecting any subset of coordinates of the torus preserves each centered box, and averaging the potential over all such reflections preserves strict positivity while removing linear and mixed quadratic terms. Thus common positive diagonal quadratics plus arbitrary label constants lose no generality *within the label-dependent quadratic class*. The new theorem is stronger since it does not require differentiability at all.

When labels are missing, an occupied box can have radius above \(1/6\) in a coordinate whose neighbor is absent. The proof above does not cover this case. For example, with active centers \((0,0),(1/2,0),(0,1/2)\), radii \((1/6,1/6),(1/9,1/4),(1/4,1/9)\) have volume \(1/3>25/81\) and satisfy the elementary per-pair order-three, order-four and three-plus-three nine-grid necessary conditions that do not use full occupancy. These conditions alone are insufficient for missing labels. The example itself is nevertheless impossible: on the translated five-grid with translation \((1/180,1/180)\), write \(P_n=(1/180,1/180)+(n\bmod5,\lfloor n/5\rfloor)/5\) modulo one. The four points with indices \(23,0,7,14\) are inside the open support. In fact \(P_{23}\) and \(P_{14}\) lie in the second and third boxes respectively, while \(P_0\) lies in the first and \(P_7\) in the second. The APs \((23,0,7,14)\) and \((0,14,23,7)\) have nonzero doubled steps and opposite defects, a contradiction. The independent checker verifies each strict membership and both APs using exact fractions. This excludes this particular candidate, not arbitrary missing-label supports. Shifted centers and non-box supports remain outside the product theorem.

## 6. Exact discovery and verification

search_four_torsion_cancellation.py (earlier working note) generates translated-grid support masks using all rational boundary cells and searches for positive cancellation combinations; a numerical LP is only used to propose combinations and each is then checked rationally. It found certificates for all six above-product denominator-90 candidates from the prior search, after 953 distinct support masks. Every certificate is exactly the three-progression pattern in section 2, on a translated 9-grid. The certificate file four_torsion_cancellation_certificates.json (earlier working note) records radii, translations, progression points and rational weights. The universal theorem is proved analytically independently of the search. four_continuous_pair_cuts.py (earlier working note) also verifies the exact planar maximum by rational vertex enumeration for the four assignments of diagonal pair witnesses. The combinatorial rounding proof extends that result to all dimensions without enumerating vertices.

An independent general-dimensional exact rounding regression is in check_four_pair_rounding.py (earlier working note). The previous restricted quadratic results and arbitrary-support torsion results remain useful, but the sharp product bound now supersedes the \(7/12\) upper bound for this fully occupied centered-box class. It does not improve the general integer \(r_4(N)\) lower or upper exponent.
