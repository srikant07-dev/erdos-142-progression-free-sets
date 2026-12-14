# A two-arc construction for four-term progressions

For all sufficiently large \(N\) there is an absolute \(c>0\) such that

\[
 r_4(N)\ \ge\ c\,N(\log N)^{1/4}
 \exp\!\left(-2\sqrt{2\log(9/5)\log N}\right). \tag{1}
\]

All logarithms are natural. The exponential coefficient \(2\sqrt{2\log(9/5)}\) is smaller than \(2\sqrt{\log(24/7)}\), the coefficient obtained by using the three-term construction of Elsholtz, Hunter, Proske and Sauermann for four terms. Algebraically this comparison is \((9/5)^2<24/7\). The method of pulling back a torus slice is due to earlier work. The four-point inequality below uses two intervals of unequal lengths. Priority for (1) has not been established. [Elsholtz–Hunter–Proske–Sauermann, Theorem 1.1](https://arxiv.org/html/2406.12290v1) · [Green–Wolf](https://arxiv.org/abs/0810.0732) · [O’Bryant, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p59/pdf/)

## The one-dimensional inequality

On the circle \(\mathbb T=\mathbb R/\mathbb Z\) let \(A=(-1/6,1/6)\) and \(B=1/2+(-1/9,1/9)\), taking images modulo one. These disjoint open arcs have total measure \(1/3+2/9=5/9\). Write \(T=A\cup B\). For \(x\in T\), define \(\ell(x)=0\) on \(A\) and \(1\) on \(B\). There is a unique real offset \(u(x)\) in the stated interval around zero such that \(x=\ell(x)/2+u(x)\pmod1\). Set \(F(x)=u(x)^2+\ell(x)\).

**Lemma.** For a circle progression \(x_j=x_0+jh\) with \(j=0,1,2,3\) and all \(x_j\in T\),

\[
 F(x_0)+F(x_3)-F(x_1)-F(x_2)\ \ge\ \|2h\|_{\mathbb T}^2, \tag{2}
\]

where \(\|t\|_{\mathbb T}\) is the distance to the nearest integer.

Write \(u_j=u(x_j)\), \(\ell_j=\ell(x_j)\), and \(D_j=u_j-2u_{j+1}+u_{j+2}\) for \(j=0,1\). The torus equations give \(D_j\in\tfrac12\mathbb Z\). Since \(|u_i|<1/6\), we have \(|D_j|<2/3\). Thus \(D_j\) is zero if \(\ell_j=\ell_{j+2}\), and otherwise it is \(1/2\) or \(-1/2\).

If \(D_0=0\), the extrapolated fourth offset is \(2u_2-u_1=(3u_2-u_0)/2\), of magnitude strictly less than \(1/3\). Its difference from \(u_3\) therefore has magnitude strictly less than \(1/2\), so \(D_1=0\). Reversing the progression proves the converse. When both vanish, the four offsets are a real arithmetic progression of some step \(v\), and \(\ell_0=\ell_2,\ \ell_1=\ell_3\). The labels cancel on the left of (2). The remaining difference of squares equals \(4v^2\), and \(2h=x_2-x_0=2v\pmod1\). This proves (2) in this case.

When both \(D_j\) are nonzero, the endpoints of each triple have opposite labels. If its center belonged to \(B\), the one endpoint in \(A\) and the other endpoint in \(B\) would give \(|D_j|<1/6+3/9=1/2\), a contradiction. The two centers are in \(A\), with both endpoints in \(B\). The label contribution in (2) is then \(2\), and the quadratic part is bounded below by \(-2(1/6)^2\). This exceeds what is required, since \(\|2h\|_{\mathbb T}^2\le 1/4\). This exhausts all cases.

## The integer construction

In \(T^d\) let \(G(x)=\sum_{i=1}^d F(x_i)\). Under uniform probability on \(T^d\) these summands are independent and belong to \([0,2]\), so their sum has variance at most \(4d\). Chebyshev gives an interval of length \(8\sqrt d\) containing at least \(3/4\) of the mass. Cover it by intervals of width \(w\), where \(0<w\le\sqrt d\). Some slice \(S\) on which \(G\) lies in one of them has normalized torus measure

\[
 \mu(S)\ \gg\ (5/9)^d w/\sqrt d. \tag{3}
\]

For any four points of \(S\) in progression with common difference \(h\in\mathbb T^d\), sum (2) over their coordinates. Since all four \(G\)-values are in an interval of width \(w\), the result gives \(\sum_i\|2h_i\|_{\mathbb T}^2\le 2w\).

Write \(E\) for the image on the torus of the real Euclidean ball of radius \(\sqrt{2w}\). Its measure is at most \((4\pi e w/d)^{d/2}\). This upper bound follows by integrating \(\exp(-d|x|^2/(4w))\) over \(\mathbb R^d\), since on the ball the integrand is at least \(e^{-d/2}\). Take

\[
 w=\frac{d}{16\pi e}N^{-2/d}.
\]

Then \(\mu(E)\le 2^{-d}/N\). For uniform \(\theta\in\mathbb T^d\), every nonzero integer multiple \(2j\theta\) is uniform. A union bound gives a \(\theta\) for which \(2j\theta\notin E\) for every \(1\le j<N\). Fix this \(\theta\). Some translate \(t\) makes the set \(\{n\in[N]:t+n\theta\in S\}\) have size at least \(N\mu(S)\), by averaging over \(t\). A four-term integer progression of step \(j>0\) in this set would force \(2j\theta\in E\), a contradiction.

Put \(a=\log(9/5)\) and take \(d=\lceil\sqrt{2\log N/a}\rceil\). Then \(w\le\sqrt d\) for all sufficiently large \(N\), and (3) gives

\[
 r_4(N)\gg N\sqrt d\,\exp(-ad-2\log N/d).
\]

If \(x=\sqrt{2\log N/a}\), the rounding cost is \(a(d-x)^2/d=O(1/d)\), proving (1).

The open arcs ensure strict inequalities at both half-integer thresholds in the proof. They retain the full stated measure. The avoidance argument allows \(2h=0\) in (2) and explicitly removes such multiples at the integer embedding step. Larger \(k\) also inherit (1), although Rankin-type constructions give a better power of \(\log N\) for \(k\ge5\). The argument gives no upper bound for \(r_4(N)\) and no comparison between the true maxima \(r_3(N)\) and \(r_4(N)\) beyond their usual monotonicity.

## An exact check of the arc patterns

The accompanying program checks all sixteen label words and all their permitted pairs of half-integer second differences. For any such pair \(D_0,D_1\), the offsets take the form \(u_j=x+jv+s_j\) with \(s=(0,0,D_0,2D_0+D_1)\). The four open constraints \(|x+jv+s_j|<R_j\) can be checked by eliminating \(x\), then intersecting the resulting open intervals for \(v\), all in rational arithmetic. The feasible words were \(AAAA,ABAB,BABA,BBBB\) with both differences zero and \(BAAB\) with opposite nonzero differences. This is an independent check over real offsets. The volume and averaging steps above have a written proof. [Executable check](../checks/check_four_term_arcs.py)

## Optimality for two arcs with antipodal centers

Consider two disjoint open arcs centered at \(0\) and \(1/2\), of radii \(R\ge S>0\) respectively. Suppose a bounded measurable \(F\) on their union satisfies (2), even with any fixed positive multiple of its right-hand side. Then the combined length is at most \(5/9\). The names of the arcs can be arranged by translation to put the longer one first.

First \(R\le1/6\). Otherwise the period-three progression through \(1/2,1/6,-1/6\) lies in the union. Applying (2) at each starting position and adding gives zero on the left and a strictly positive number on the right.

For the remaining obstruction assume \(R+S>1/4\) and \(R+3S>1/2\). We show these two conditions are incompatible with (2). On compact subintervals of the two arcs we may smooth \(F\) by a common smooth, nonnegative convolution kernel of integral one supported on \((-\eta,\eta)\). Every quadruple at distance greater than \(\eta\) from the arc boundaries still obeys (2), by averaging all its common translates of size at most \(\eta\). Denote the smoothed profiles in the coordinates relative to each center by \(f_A,f_B\).

On the first arc \(f_A\) is strictly convex in the interior where smoothing applies. Indeed apply (2) to offsets \(x,x+t,x+2t,x+3t\) within that arc, divide by \(t^2\) and pass to zero. The left side tends to \(2f_A''(x)\) and the unscaled right side tends after division to \(4\). On the common offset interval \((-S+\eta,S-\eta)\) we also have \(f_A'=f_B'\). Use the alternating labels \(ABAB\) with the same offsets \(x,x+t,x+2t,x+3t\) and circle step \(1/2+t\). The linear term in the left side is \(2t(f_B'(x)-f_A'(x))\); either sign of \(t\) is possible. Thus \(f_B-f_A\) is constant on the common offset interval.

Choose a real \(t\) with \(1/2-R-S<t<\min(2S,1/4)\). This interval is nonempty by the two assumed inequalities. There are \(x,x-t\in(-R,R)\) and \(y,y-t\in(-S,S)\) with \(y=x+1/2-2t\). Indeed \(x\) must lie in the intersection of \((t-R,R)\) and \((3t-S-1/2,S+2t-1/2)\). Each interval is nonempty, and the cross endpoint inequalities follow from \(t>1/2-R-S\) and \(3t<3/4<1/2+R+S\). Choose \(\eta\) smaller than the points' distances to the respective boundaries. The four circle points \(x,x-t,1/2+y,1/2+y-t\) are a progression of step \(-t\). Its left side in (2) after smoothing is

\[
 [f_A(x)-f_A(x-t)]-[f_A(y)-f_A(y-t)].
\]

This is negative since \(y>x\) and \(f_A\) is strictly convex. This contradicts (2). We have proved that either \(R+S\le1/4\) or \(R+3S\le1/2\). In the second case \(2(R+S)\le(4R+1)/3\le5/9\), which proves the optimality assertion.

The five-torsion grid alone yields \(\mu(T)\le3/5\): four of its points would contain progressions exchanging endpoint and middle pairs, whose defects cancel. **A subsequent nine-torsion argument sharpens this to \(\mu(T)\le5/9\) for arbitrary measurable supports**, even under mere strict positivity for nonzero doubled steps. Thus the two arcs attain the global support-measure optimum for this inequality on the circle. See the continuation proof (earlier working note) and exact certificate checker (earlier working note). This does not exclude better multidimensional supports or other constructions.
