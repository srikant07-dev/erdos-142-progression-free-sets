# Independent check of the fifth-root manuscript

13 December 2026. I checked the [manuscript](../supplement/cycle5_fifth_root.md) against the [original question](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/142.lean) and reconstructed its argument. **Internal review passes after one correction in §1.** This is an upper bound for length three. It gives neither a matching lower estimate nor the relative-error asymptotics requested in #142. This review does not establish priority or external acceptance.

## Checks and correction

1. **Regularization.** In the first draft the factor 90 did not follow from a failed positive regularity test. At \(u=1/(100d)\) the logarithmic threshold is only \(\log2\). The current proof uses 60. Concavity gives \(\log(1+100du)\ge100du\log2\) for positive u in range. For negative u, \(l\le |u|/0.99\) and \(-\log(1-100d|u|)\ge100d|u|\) whenever failure is possible. These suffice for the disjoint intervals because \(6\log26/60<\log2\). The arc bound counts at most \(\lceil8\pi\rceil=26\) cells per coordinate. Differences of points within one joint cell lie in \(B_{1/4}\). The argument covers jumps in cardinality, as only monotonicity and total variation are needed.

2. **Preparation and Fourier comparison.** The slice means share their center domain. The lower ratio \(2/(1+10^{-10})-(1+2^{-12})\) exceeds \(1-2^{-11}\). The normalized count is \(n\) times the number of ordered endpoint pairs divided by \(|A'|^2 |C|\), giving exactly the factor in (2). Both the image under multiplication by two and its smaller shifts fit in the padded set by \(|1-z^2|\le2|1-z|\) on the circle. On the needed domain the self term of the padded Bohr measure, multiplied by \(\beta\), lies in \([u^2,u]\) and each cross term equals u. This gives the claimed deficit and later the interval \([(1-u)^2,1-u]\). In the moment comparison the passage to the difference convolution occurs before adding the constant. The coefficientwise triangle inequality uses nonnegative Fourier coefficients of the autocorrelation of U. The moment at order \(p_0\) suffices because every other integer moment of the balanced correlation, including odd orders, is nonnegative under that same measure. The lower bound \(2^{1/16}-10^{-6}>33/32\) follows by taking sixteenth powers.

3. **Tilted selection.** For any positive integer q, the chance of retaining both points is \((a^2\beta F(x-y))^q\), including the diagonal. In the tilted expectation the factor \(s^2\) cancels the normalization of the two surviving draws. Multiplying the retention probability by \((T/F)^q\) gives \((a^2\beta T)^q\) on positive pairs and zero contribution on never-retained pairs. Empty intersections receive no tilted mass. The two Markov exceptions have combined probability at most one half. This gives one common E for both bounds in (4). The first mean bound uses \((33/32)(128/129)>4^{1/10000}\).

4. **Stopping.** Only \(q_1,q_2,\ldots\) need to be nonincreasing. Every failure increases the next level by more than \(1+\epsilon\), so \(j\le1+M/\log(1+\epsilon)\). The sum of subsequent orders through j is bounded above by \((2^{50}+2)j+(M/\log(2M))(1+\log j)\). This is \(O(M)\) with absolute constants. All inputs have \(T\ge1\), giving \(h=O(M^2)\). The next order controls the upper tail on the very square on which the last sift controls the inverse moment. No comparison across different endpoint laws is required. The two one-sided \(L^p\) bounds add to less than \(5\epsilon\) because \(p\ge64\) and \(p\le\epsilon Q\le\epsilon q_j\).

5. **Translated Gram estimate.** In the normalized real Hilbert space, the squared norm of \(\mathbb E D^{\otimes p}\) equals \(\mathbb E\langle D,D'\rangle^p\) with independent copies. The four pair terms in this last inner product each have the same marginal law and their constants cancel. They need not be mutually independent. The other tensor norm is unchanged by the common shift of both vectors in its square. Cauchy–Schwarz therefore bounds each one-coordinate replacement in \(L^p\) by \(\sqrt{20\epsilon(1+\epsilon)}\,\sigma\), including the second replacement with reversed shift. Averaging the resulting independent fresh pair gives (6) by Jensen. The inequality \(80\epsilon(1+\epsilon)<2^{-30}\) supplies the stated tolerance. These inequalities hold separately for every shift, so the application to data-dependent differences is legitimate.

6. **Sampling.** The bad-mean alternative yields \(J(w)\le24^{-p}<\exp(-p)\). The expected count of false positives is at most \(|W|\exp(-pl/8)\le |E|^2/(128^2|W|)\). The other Markov failure probability is at most \(32\cdot2^{-12}\). Hence at least half the tuples satisfy both tests, including when E is tiny and l rounds to one. Counting tuples with repetitions is correct. For fixed z and shift t there is at most one source tuple. The translated good empirical test and the false-positive bound lose at most \(|E|/16\) points apiece since \(E+S-S\subseteq W\). The resulting \((7/8)\exp(-p/2)>\exp(-p)\) suffices. This proof uses only a single difference.

7. **Actual move.** Write \(A_0=H(0)\), \(A_1=\mathbb E_{Y^2}H(t-t')\). The excluded mass is at most \(4(A_0-A_1)/3\), so (10) follows even for \(A_0<\sigma\). The phase argument uses a regular R, with \(c_0=2^{-24}\) sufficient for \(400c_0<2^{-15}\). The signed-sum avoidance follows by solving for the last selected character. Rotation costs no modulus and a factor's log mean is at least \(1/8-1/16\). The regular common radius can be chosen at least half the minimum of the two prescribed radii. Parseval gives a maximizing density on an actual translate of V. It is the points of \(A'\) on that translate that are retained. The preparation loss has already been included in (11).

8. **Path and embedding.** The increment in log density is at least \(j\min(\log(1+2^{-12}),\log(1+\epsilon))\). The index sum is \(O(M)\). The rank cost is \(O(M^2+M^4/p)\ll M^3j\log(2M)\) since \(j+1\le2j\). Thus the rank stays polynomial and the accumulated radius loss through the terminal two dilations is \(O(M\log(2M))\). The same rank bound holds for every prefix of the path. The iteration cannot continue indefinitely. Combining the exact diagonal count with the arc volume lower bound gives the asserted \(M^5\log^2(2M)\) inequality. For the interval the congruence discrepancy is at most \(2N-2\), and \(M\le\log(4N+2)+2\) for nonempty sets. Thus the inversion loses just the displayed two logarithms.

## Independent finite checks

The following standalone Python test uses raw difference counts in place of F, since the identities are homogeneous. It enumerates every pair of nonempty sets in the cyclic group of order five. For the sift it sums over all ordered shift tuples. For the translated estimate it checks both coordinate replacements and the centering inequality with exact integers. The run printed `1922 9610 PASS`. This finite test checks algebra and constants only.

```python
from fractions import Fraction as Q
from itertools import product
n=5
G=range(n)
subs=[[i for i in G if a>>i&1] for a in range(1,1<<n)]
c=d=0
for A,X in product(subs,repeat=2):
    F=[sum((a-z)%n in A for a in A) for z in G]
    for q in [2,3]:
        t2=sum(F[(x-y)%n]**q for x,y in product(X,repeat=2))
        pos=sum(F[(x-y)%n]>0 for x,y in product(X,repeat=2))
        tot=inv=0
        for v in product(G,repeat=q):
            E=[x for x in X if all((x-t)%n in A for t in v)]
            tot+=len(E)**2
            inv+=sum(Q(1,F[(x-y)%n]**q) for x,y in product(E,repeat=2))
        assert (tot,inv)==(t2,pos)
        c+=1
    for p in [2,4]:
        D=sum((F[(x-y)%n]-F[(a-y)%n]-F[(x-b)%n]+F[(a-b)%n])**p for x,a,y,b in product(X,repeat=4))
        H=sum(F[(x-y)%n]**p for x,y in product(X,repeat=2))
        for w in G:
            T=lambda x,y:F[(x-y+w)%n]
            L=sum((T(x,y)-T(a,y))**p for x,a,y in product(X,repeat=3))
            R=sum((T(x,y)-T(x,a))**p for x,a,y in product(X,repeat=3))
            assert max(L,R)**2<=D*H
            m=sum(T(x,y) for x,y in product(X,repeat=2))
            assert sum((len(X)**2*T(x,y)-m)**p for x,y in product(X,repeat=2))<=2**(p-1)*len(X)**(2*p-1)*(L+R)
            d+=1
eps=Q(1,2**44)
assert 80*eps*(1+eps)<Q(1,2**30)
assert (Q(33,32)/Q(129,128))**10000>4
assert (1-Q(1,2**10))-Q(4,3)*(eps+Q(1,2**10))>1-Q(1,2**8)
assert (1-Q(1,2048))*(1-Q(1,16384))**2*(1-Q(1,256))*(1+Q(1,128))>1+Q(1,4096)
print(c,d,"PASS")
```
