# From the two-state table to a uniform bound for integer intervals

13 December 2026. Internally checked, computer-assisted working theorem. The sources, scope and replay are in [the review](../audits/frontier_review.md). The geometric model is due to Deldor14, with parameters and witness from Danil Pokulevskii (555tery) and a corrected comparison by Alexander Stephen Donahue and collaborators in [Envelope, §§2–5](https://github.com/0thernes/erdos-142-frontier-dossier/blob/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/tower_envelope/Envelope.tex). We use their table directly. Our contribution here is the quantitative transfer using the slack, a two-row seed and unequal coordinate weights. We make no priority claim.

Let \(L=\ln N,\ r=0.5805096579441,\ A_*=-\ln r\). For every sufficiently large integer N,
\[
 \ln(N/r_3(N))\le\sqrt{8A_*}\sqrt L + (14.51+o(1))L^{1/4},
 \qquad \sqrt{8A_*}<2.08585491480 .
\]
Equivalently the leading coefficient with both logarithms in base two is less than 2.50536707964. Only the leading coefficient is being converted here. Keeping the exact r avoids hiding the remainder in a rounding allowance. The difference from the source lower rate 0.58050965794 is \(4.1\cdot10^{-12}\). The fourth-root estimate is more useful than those last digits. The new secondary bound is larger than the one in [cycle 3](cycle3_construction.md) for a different, asymptotically weaker construction. No practical crossover is asserted.

## 1. Enclosures and the positive margin

Use the parameters, displacement v, operator T and legality rules of the coarse transfer, §§1–2 (earlier working note), with two changes. In every strip v includes the summand et, and throughout this proof the trim is \(\epsilon=10^{-15}\). The first convention is already used in the coarse checker. Write \(q=(s,t)\), \(p=(v-gs-et)/(2a)\) and use the sup norm. The piecewise bilinear formula is continuous, with \(0\le p\le(s-1/4)_+\), \(p<1/4\), and Lipschitz constant at most 2. The exact checker bounds the sum of the two coordinate derivative suprema on each strip by 2 using corners. Subdivide a segment at the strip cuts to get the global statement. It also checks the endpoint ranges and the transition norm bounds.

Here are the details required to use the source's enclosures. In physical coordinates
\[
 Tf=\frac1{2a}\int_A^B f(z,s)\,dz+\frac1{4a}\int_E^D f(z,-2s)\,dz .
\]
Use f bilinearly interpolated on the \(32769\times129\) grid and \(b=0.58050965\). The following checks bridge the finite source table to this integral.

* For a row of values \(w_j\), the integral up to grid position \(i+d/q_0\) in grid units is half the sum of the previous adjacent pairs plus \(w_i d/q_0+(w_{i+1}-w_i)d^2/(2q_0^2)\). Use no fractional term at the last knot. Linear interpolation of the two child rows commutes with integration. Child row coordinates at column i are \(56+i/512\) and \(128-i/256\), hence do not cross an interior child knot inside a parent grid cell. The factor for converting the weighted sum of primitives to T is \(1/(4a\cdot32768)\). The replay computes exact nodal residuals \(Tf-bf\), rounded outward to hundred-thousandths.
* In grid coordinates a primitive with endpoint X and child ordinate u has pure column second derivative \(f_1(X,u)X_1^2+2 f_2(X,u)X_1u'\) and pure row second derivative \(f_1(X,u)X_2^2\) within each smooth piece. Both X and u are affine along a coordinate line, the latter constant in the second direction. At endpoint crossings the first line derivatives agree by continuity of f and the integrated row interpolation. At a child knot use the one-sided formula on the closed parent cell. A constant endpoint at a grid knot causes no derivative term from endpoint motion. For a unit interval, a second derivative bounded above by C puts the chord at most \(\max(C,0)/8\) above the function, by subtracting a quadratic. Interpolating each coordinate consecutively adds the two bounds. For a lower bound use the maximum of zero and both signed extremal slopes multiplied by the endpoint coefficient, and absolute values for the mixed term. The four coefficients are \(-2,2,-1,1\), their common factor as above. Apply the other sign for the upper bound. The term bf interpolates exactly. Corner ranges contain every endpoint on the entire band. These are the operations in the source replay's band routine, with no estimate across a strip cut.
* A step correction depending only on s has a continuous piecewise linear primitive. Its extrema on each endpoint range are attained at endpoints or intervening knots, including when the correction changes sign. The source checker encloses each signed endpoint contribution in this way. Using a half-open band convention with the final right endpoint included does not change the integrals.

In a row let m,M bound f. Write \(R_-,U,S_-\) for the integer lower residual, lower correction and lower correction-image fields (zero-based positions 4, 6 and 8). Put \(G=f+U/1000\) on that band. The preceding checks give
\[
 TG-rG\ \ge\ (R_-+S_-)/10^6 -(r-b)M-rU/1000 .
\]
The [new rational checker](../checks/check_frontier_transfer.py) verifies on all 514 rows that \(0<G\le10^{10}\) with a uniform positive minimum. After subtracting \(4\epsilon\,10^{10}\) the right side is at least \(210948365699/10^{16}>0\). This subtraction covers both ends of both branch intervals, even for disappearing short intervals. Thus \(T_\epsilon G\ge rG\) for the trimmed operator. The same test fails at \(r+10^{-13}\) even before the subtraction. That failure only limits this test.

The terminal volume is \(1/3\). With \(W(s)=1/2+\min(s,1/4)\), the untrimmed one-step mass is W. Every band satisfies
\[
 V_{2,\epsilon}\ge (W(s)-4\epsilon)/3\ge 0.715\,r^2 G/10^{10}.
\]
The checker uses the left endpoint for W and the upper band value for G. At the root, \(G(0,0)>0.6655\cdot10^{10}\). By positivity and induction the volume at this root for every \(d\ge2\) is at least \(0.475\,r^d\). The factor 0.475 is charged once per block.

## 2. Variable coordinate weights

Use the low and high updates of the coarse transfer. The trim confines the adjusted coordinate \(z=y-p(q)\) to \([\epsilon,1/2-\epsilon]\) or \([1/2+\epsilon,3/4-\epsilon]\), respectively. The additional row cap \(y<1/2+s\) remains in force. For three states summing to zero, their legal angular vectors cannot sum to the all-halves vector. Indeed the first row sum lies strictly between 0 and 3/2, so it would equal 1/2. All three points must use the low update, which preserves zero state sum and leaves the suffix unchanged. Iteration contradicts the terminal interval \((1/6,1/2)\).

Number rows from 0. Set \(\theta=\epsilon^2/100=10^{-32}\), \(w_i=\theta^i\), \(F=\sum w_i y_i^2\). For X define the diagonal integer map K(X) with entry \(2^{h_i}\), where \(h_i\) counts the high branches strictly before i in X's block. We claim for every legal modular midpoint \(X+Z=2Y\) that
\[
 F(X)+F(Z)-2F(Y)\ \ge\sum_{i<d} (\epsilon^2/100) w_i\,\|[K(X)(X-Z)]_i\|_{\mathbb T}^2. \tag{1}
\]
Until the first row i that wraps or takes mixed branches, states are ordinary midpoint triples by affinity and the angular suffixes remain modular midpoints. Earlier rows have defect \(w_j\delta_j^2/2\), where \(\delta_j=y_j(X)-y_j(Z)\). Their covered distances are at most \(|\delta_j|\), since the same affine update multiplies differences by 1 or −2. Reserve half their defect to pay their terms on the right. If there is no exception this suffices.

At the first exception let \(Q=\|q_X-q_Z\|_\infty\). Each preceding update has state norm at most 4 and row forcing coefficient at most 3. Weighted Cauchy–Schwarz gives
\[
 w_i Q^2 \le \frac{9\theta}{1-16\theta}\sum_{j<i}w_j\delta_j^2
 \le 18\theta\sum_{j<i}w_j\delta_j^2 .
\]
So the other half of the earlier defect contributes at least \(w_i Q^2/(72\theta)\). All subsequent rows together can cost at most \(2w_i\theta/(1-\theta)\). The exceptional row cannot be terminal, as the terminal interval has length less than 1/2.

* A positive carry gives squared defect at least 1/2 by convexity and \(y_Y\ge0\).
* A negative carry with low endpoints and high middle would give child angular vectors summing to the all-halves vector and child states summing to zero. Indeed the state linear parts cancel and \(2(y_X+y_Z)-2/3+8/3-4y_Y=0\). This is excluded above. Otherwise either the middle is low or an endpoint is high. Thus \(2z_Y-z_X-z_Z\le1-4\epsilon\). Substitution gives \(2p_Y-p_X-p_Z\ge4\epsilon\). The midpoint state relation and Lipschitz bound give \(Q\ge 2\epsilon\). The available earlier credit in units of \(w_i\) exceeds \(2/(1-\theta)+1\), covering even a negative current defect. [Lean](../lean/FrontierCarry.lean) checks the scalar carry algebra.
* In an ordinary midpoint on mixed branches, \(|\delta_i|+2Q\ge2\epsilon\) from the separation of the adjusted rows. If \(Q\ge\epsilon/2\), credit \(Q^2/(72\theta)\) covers the later tail and leaves at least \(\epsilon^2/4\) since the current defect is nonnegative. Otherwise \(|\delta_i|\ge\epsilon\), giving at least the same surplus after the tail.

Thus the remaining surplus is at least \(w_i\epsilon^2/4\). The right side from i onwards costs at most \(\epsilon^2 w_i/(400(1-\theta))\) by the trivial circle bound, proving (1). This does not assume agreement after the exception.

## 3. Optimizing the integer bound

Take total dimension D in J blocks of balanced sizes \(d_j\ge2\), \(J\asymp\sqrt D\). Multiply the legal sets and add the heights. The product volume is at least \(0.475^J r^D\), the height at most \(J/(1-\theta)\). Let P be the geometric mean of all D weights on the right of (1). Each block starts its weights afresh. Therefore with \(T=-\ln\theta\),
\[
 -\ln P= T +\frac{T}{2D}\sum_j d_j(d_j-1)
         = TD/(2J)+O(1).
\]
There are at most \(2^D\) diagonal maps from all branch strings. For any fixed such map and any nonzero integer difference of absolute value below N, the image of a Haar slope times the difference is Haar by surjectivity. For band width \(w=DP N^{-2/D}/(64\pi e)\), the weighted ball of squared radius \(2w\) has measure at most \((4\pi e w/(DP))^{D/2}\), by extending nearest representatives to Euclidean space and using the Gaussian integral. A union bound over fewer than N positive differences and all maps costs at most \(2^{-D}\). Fix a slope avoiding all these balls. This is why using a map depending on an endpoint is legitimate.

Partition by the summed height into at most \(2+J/((1-\theta)w)\) bands. A largest band, followed by averaging over the translation of the fixed slope, supplies at least N times its measure in integers. A nonconstant progression would force a covered endpoint difference into a forbidden ball by (1). Write \(\beta=-\ln(0.475)\). With \(D\) nearest \(\sqrt{2L/A_*}\) and \(J\) nearest \(\sqrt{TD/(2\beta)}\), the estimate becomes
\[
 \ln(N/r_3(N))\le A_*D+2L/D+\beta J+TD/(2J)+O(\ln D)
 =\sqrt{8A_*L}+\sqrt{2\beta T}(2/A_*)^{1/4} L^{1/4}+O(\ln L).
\]
Both rounded choices are admissible eventually. The rational log enclosures give \(\sqrt{2\beta T}(2/A_*)^{1/4}<14.51\). This concerns a particular construction at every sufficiently large N. There is no matching unrestricted upper estimate or ratio-one formula.
