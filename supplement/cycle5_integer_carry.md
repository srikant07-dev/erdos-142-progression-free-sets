# A carry correction for actual integer progressions

13 December 2026. Working proof with [finite verification](../checks/cycle5_integer_carry.py). This strengthens [the independent-coordinate obstruction](cycle5_balanced.md) in the setting of ordinary integers. The correction charges the label cost of a carry to the digit that produced it.

## Claim

Fix an odd base \(q\ge3\). Allow any subset of digits and any assignment of r labels to these digits. A layer consists of **all** d-digit words from the alphabet with prescribed counts of each label, including leading zeros when those digits are allowed. A union of layers is safe if every ordinary three-term progression of its integers becomes affine in each of the d low digits of \(2x\bmod q^d\). Define
\[
 B=\begin{cases}5&r=2,\\ r(r+1)2^{r-2}&\text{otherwise},\end{cases}
 \quad K=r(2B-1),\qquad \tau=\lceil q/2\rceil/q.
\]
The density of a safe union in \([0,q^d)\) is at most
\[
 2^r\sum_{i=0}^{\min(K,d)}\binom di \tau^{d-i}
 \le 2^r(K+1)(2d)^K\tau^d .
\]
This yields the sharp exponential rate \(\tau\) for fixed r as d tends to infinity, uniformly in odd q. The same bound on the exponential rate holds for \(r^3 2^r=o(d)\). In particular the limiting rate as both d and q grow is at most \(1/2\) in this regime.

## Two digits suffice to close a carry

In one nonempty layer let A consist of the digits whose label has prescribed count at least \(2B\). Suppose \(|A|>\lceil q/2\rceil\). Then A contains two consecutive digits \(u,u+1\) in the ordinary linear ordering, since every other digit gives the maximum possible size without such a pair.

For each modular midpoint \(x+z\equiv2y\bmod q\) in A let \(c=(x+z-2y)/q\in\{-1,0,1\}\). Choose high digits
\[
 (X,Y,Z)=(h-c,h,h),\qquad h=u+1_{c>0}.
\]
These are in A and \(X+Z-2Y=-c\). Thus the integers
\((x+qX,y+qY,z+qZ)\) form an ordinary progression. With \(e(t)\) the unit vector of the label of t, the **total** label discrepancy of its two positions is
\[
 v=e(x)+e(z)-2e(y)+c(e(u)-e(u+1)).
\]
In particular it equals \(f(x)+f(z)-2f(y)\) for the vector-valued function
\[
 f(t)=e(t)+(t/q)(e(u)-e(u+1)).
\]
The factor \(t/q\) is essential. A bound on the original low label discrepancy alone would ignore the high digit's cost.

Put \(g(t)=2t\bmod q\) in least nonnegative representatives. It is injective because q is odd. For **every** vector a of real prices on labels, order A by \((a\cdot f(t),g(t))\). At the maximum y there are \(|A|-1>(q-1)/2\) smaller elements. The set of smaller elements intersects its reflection in y because both avoid y. Thus some modular triple has \(a\cdot v<0\) or \(a\cdot v=0\) and \(\Delta g<0\). Here the lexicographic ordering works for arbitrary real prices, including ties.

Consequently \(a\cdot v\ge 1_{\Delta g<0}\) for all triples is infeasible. By the [finite alternative and minor argument](cycle5_balanced.md) there is a zero sum of at most B columns, with repetition, containing at least one negative-tag triple. Indeed the rank is at most \(r-1\), and a vertex with \(t\le r\) supported columns has rank \(t-1\). Expand a maximal minor by multilinearity. Each column contributes two low-digit incidence choices and one correction parallel to \(e(u)-e(u+1)\). Two corrections make the determinant zero. Incidence minors have magnitude at most one by expansion along a sparse column, or vanish when all columns sum to zero. Thus the minor is bounded by \(2^{t-1}+(t-1)2^{t-2}=(t+1)2^{t-2}\), including the empty minor for \(t=1\). Summing the absolute cofactors costs at most \(r(r+1)2^{r-2}\). For two labels the scalar magnitudes are at most 3. A negative-tag zero works alone, otherwise pair a tagged column with one of opposite sign. The least positive integer ratio has sum at most 5, attained as a ratio bound at magnitudes 2 and 3.

Place an undirected edge between endpoint labels for **each digit position** of each selected block. The total zero discrepancy implies every degree is twice the middle count at that label. Orient along Euler circuits. We may swap the endpoints at the low position independently of the high position, because each swap preserves its endpoint sum and the low tag. The three histograms now agree and each uses at most \(2B\) of any label.

Concatenate the blocks in base \(q^2\), placing a negative-tag block first at the least significant end. Fill the prescribed histogram by appending identical digits in all three words, possible by the definition of A and nonemptiness of the layer. The result is an ordinary integer progression by the exact block equalities. Its lowest doubled digit has \(\Delta g<0\), regardless of all higher digits. In particular the progression is nonconstant. This contradicts safety.

## Count, sharpness and boundary of the claim

Thus \(|A|\le\lceil q/2\rceil\). At most K positions use the remaining labels. Choose their positions and allow arbitrary digits there, bounding the other positions by \(|A|\) choices each. Group layers by the subset of labels used at least \(2B\) times. Each of the at most \(2^r\) subsets determines the same frequent alphabet for all layers in its group, so the preceding count covers their union. For \(1\le K\le d\), the logarithm of the ratio of the sum bound to \(\tau^d\) is at most
\[
 r\ln2+\ln(K+1)+K\ln(2ed/K)
\]
by the binomial bound and monotonicity of \(x\ln(2ed/x)\) up to \(d\). This is \(o(d)\) since \(K=O(r^3 2^r)=o(d)\).

For sharpness use the initial \(\lceil q/2\rceil\) digits and one label. An integer midpoint has ordinary digit midpoints at every position since the first discrepancy is a multiple of q with absolute value at most \(q-1\), and one then strips off the lowest digit. Doubling incurs no carries. This construction has density exactly \(\tau^d\).

The obstruction covers additive digit statistics fixed by the histogram. It applies to binary prefix labels when every allowed digit cell lies wholly within one half, so that each prefix label depends only on its leading digit. It does not automatically apply to a cell straddling a half, to a rule using a changing state, or to arbitrary subsets inside a histogram. It excludes a particular proof of affine lifting, and gives no upper bound on arbitrary progression-free sets.

Recorded checks (earlier working note) search by the two endpoint histogram differences, independently of the price argument. They reconstruct ordinary progressions and test their integer equality, negative least doubled digit discrepancy, membership and all three histograms on every support over threshold and labeling through odd q of 9 for two labels and 7 for three. They use one adjacent pair per support. They do not certify the universal argument.
