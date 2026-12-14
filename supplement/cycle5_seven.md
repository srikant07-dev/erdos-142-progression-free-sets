# An optimal two-interval rule for lengths seven and eight

13 December 2026. Internal proof. This extends the [five-term construction](https://github.com/0thernes/erdos-142-frontier-dossier/blob/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/scale_stability/FiveTerms.tex) using the idea of longer words from the general draft (earlier working note). The prefix subtraction and auxiliary quadratic encoding are due to the five-term source. The changed support, local test, optimality argument and bounds below are given separately so they can be checked without relying on other claims in the draft.

For \(k=7,8\) and sufficiently large \(N\), let \(L=\log_2 N,\ a=\log_2(48/31)\). Then
\[
 r_k(N)\gg N L^{-\nu_k}2^{-6a^{1/3}L^{1/3}},
 \qquad \nu_7=1/3,\quad \nu_8=1/6.
\]
The leading coefficient is between 5.14565564 and 5.14565565. The same calculation with the draft's support of length \(19/30\) gives about 5.22122. We make no comparison of priority. The optimality below refers only to a local rule.

## 1. A rule on the circle

Represent the circle by \([0,1)\). Put \(p(u)=\lfloor2u\rfloor\), \(g(u)=2u-p(u)\). A support passes the following test for length k. For any finite nonempty list of modular k-term progressions in the support, if the sum of their p labels is constant across positions, each individual g sequence must be affine over the reals. Arbitrary lists are allowed here. Nested digit prefixes are a special case.

Take
\[
 T=[0,16/48)\ \cup\ [28/48,43/48).
\]
At length seven, every word has \(p_1+p_5-2p_3\ge0\) with indices starting at zero. If equality holds then g is affine. Thus summing over the list proves the test. At length eight every word already gives affine g without a label condition.

Here is an exact finite proof. Write a progression as \(48u_i=x+ih-48v_i\) for \(0\le x,h<48,\ v_0=0\). Winding increments are zero or one. For proposed labels and windings set
\(A_i=48v_i+(0,28)_{p_i}\), \(B_i=48v_i+(16,43)_{p_i}\).
One must have \(A_i\le x+ih<B_i\). The intervals in x intersect precisely when all lower endpoints are below all upper endpoints. Thus some h exists precisely when
\[
 \max\left(0,\max_{i<j}\frac{A_j-B_i}{j-i}\right)
 <
 \min\left(48,\min_{i<j}\frac{B_j-A_i}{j-i}\right).
\]
Strictness concerns existence of a slope. The particular slope zero can be used if all strict pair inequalities allow it. The [rational checker](../checks/cycle5_seven.py) enumerates all \(2^{2k-1}\) choices and tests whether \(2v_i+p_i\) is affine, equivalently whether g is. The survivors are listed here, with winding alternatives separated by commas.

| k | labels | windings | g affine |
|---|---|---|---|
|7|0000000|0000000, 0123456|yes|
|7|1111111|0000000, 0123456|yes|
|7|0101010|0011223|yes|
|7|1010101|0112233|yes|
|7|0000111|0123345|no, defect 1|
|7|1110000|0001111|no, defect 1|
|8|00000000|00000000, 01234567|yes|
|8|11111111|00000000, 01234567|yes|
|8|01010101|00112233|yes|
|8|10101010|01122334|yes|

The output (earlier working note) includes the slope bounds. On the earlier proposed support \([0,27/90)\cup[50/90,80/90)\) all six feasible choices for each length are affine, so requiring a positive exception there would be erroneous.

## 2. Why the local test cannot give larger measure with these two intervals

Allow any one interval per half circle, and either endpoint convention within each half. Suppose the test holds and total length exceeds \(31/48\). Denote the larger width by A, the smaller by C, and the successive gaps around the circle by b,d beginning after A. Then \(A\le1/2,\ C>7/48,\ b+d<17/48\).

If either gap is smaller than \(C/3\), take a positive step h just larger than that gap. Place the gap symmetrically between points four and five of an eight-term progression, counting from one. On each side the four points fit strictly inside their arc since \(3h+(h-\mathrm{gap})/2<C\). The word is four identical labels followed by four opposite labels. The doubled representatives are nonlinear, since adjacent differences within a half equal \(2h\) and the transition subtracts one from that difference, including at a wrap. For eight terms take this word and its reversal. For seven take the first seven and last seven and both reversals. At each position the total label is constant in either list. This violates the test, so both gaps are at least \(C/3\), and each is less than \(17/48-7/144<1/3\).

Measure positions from the beginning of A, leaving the original half labels and g unchanged. If \(A>1/3\), choose
\[
 x\in(0,A-1/3)\cap(A+b-2/3,1/3-d).
\]
The intersection is nonempty by the gap bounds and \(C>0\). The grid with spacing \(1/3\) starting at x has two points in A and one in C. Take the k-term progressions starting at each of its three points with this same step. Their label sum is constant. Doubling gives a nonconstant periodic sequence, impossible for real affine values containing a repeat. Thus \(A\le1/3\).

Now \(C>5/16\), so both gaps are less than \(17/48-5/48=1/4\). Choose
\[
 x\in(0,A-1/4)\cap(A+b-1/2,1/4-d).
\]
This is possible since both widths exceed \(1/4\) and both gaps are smaller than \(1/4\). The quarter grid has two points in each arc. The four starting points give the same contradiction since doubling has period two. This proves the claimed maximum. It leaves open supports with several components per half, different transformations, or arguments exploiting compatibility between prefixes.

## 3. Passage to integers

Choose an odd base q and \(q^d\le N\). Use all digits e whose full cell \([e/q,(e+1)/q)\) lies in T. There are at least \(31q/48-3\) such digits by rounding the endpoints. Let X consist of the nonnegative integers formed with d such digits, including leading zeros. At each \(1\le j\le d\) the normalized prefix
\(P_j(x)=(x\bmod q^j)/q^j\) belongs to T, and its label depends only on its leading digit. Write \(W(x)=\sum_j p(P_j(x))\).

For a progression in X, each prefix is a modular progression. At length seven restrict to a fixed W, so Section 1 applies. At length eight omit W. In either case \(R_j(x)=q^jg(P_j(x))=2x\bmod q^j\) is real affine along the progression. With \(R_0=0\), the coordinates of \(V(x)=((R_j-R_{j-1})/q^{j-1})_{j=1}^d\) are the base q digits of \(2x\bmod q^d\), hence affine. Oddness makes V injective on X. This step deals with carries before extracting individual digits.

For a vector z let \(E(z)=\sum z_i^2\). Use auxiliary t-tuples u of integers with \(0\le u_i<m/4\), and \(Y(u)=\sum_{i=0}^{t-1}u_i m^i\), where m is an integer at least two. Partition pairs \((x,u)\) by
\[
 W(x)\ \text{(only for seven)},\qquad E(u),\qquad E(V(x))-Y(u)+m^t .
\]
Within a cell x determines u by injectivity of Y. If the x values form a progression, V is affine so Y along it is quadratic. Each third difference of the lowest digits of Y is zero modulo m and strictly smaller than m in absolute value because the positive and negative coefficient sums have magnitude four. Stripping digits repeatedly proves each coordinate of u is quadratic. For quadratic sequences z one has \(\Delta^4(z^2)=6(\Delta^2 z)^2\). Constant energy forces every second difference of u to vanish. For affine z use \(\Delta^2(z^2)=2(\Delta z)^2\) to force u constant. Then \(E(V)\) is constant, hence V and x are constant. Translating by one gives an admissible subset of \([1,N]\).

## 4. Counting and optimization

Choose x and u independently and uniformly. The label sum W has variance at most \(d/4\) by independence of digits. The energy of u has variance at most \(tm^4\). By Chebyshev, restricting each used statistic to within twice the respective standard deviation bound retains at least \(9/16\) of pairs by independence. This uses \(O(\sqrt d)\) labels for seven, one for eight, and \(O(\sqrt t\,m^2)\) energies. The last entry has at most \(dq^2+m^t+1\) values. With \(\delta=1\) for seven and 0 for eight, pigeonholing gives
\[
 r_k(N)\gg
 \frac{(31q/48-3)^d(m/4)^t}{d^{\delta/2}\sqrt t\,m^2(dq^2+m^t+1)}
\]
for large q.

Take d nearest \(2a^{-2/3}L^{1/3}\), q the largest odd integer at most \(N^{1/d}\), \(H=\log_2(dq^2)\), t nearest \(\sqrt H\), and \(m=\lfloor2^{H/t}\rfloor\). Then \(q^d/N\to1,\ d/q\to0,\ m^t/(dq^2)\to1\) by the exponential sizes of both bases relative to their digit counts. The binary exponential cost is
\[
 ad+2t+2\log_2m\le ad+4\sqrt H+O(1)
 =6a^{1/3}L^{1/3}+O(1),
\]
since \(H=2L/d+O(\log L)\), and rounding d changes the displayed cost by at most a constant. Both d and t have order \(L^{1/3}\), giving the stated powers of L. The exact checker bounds the leading coefficient by the positive series for the logarithm with a geometric remainder. Its small integer examples check only the prefix step.
