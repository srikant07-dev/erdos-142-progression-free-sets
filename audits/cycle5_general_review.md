# Audit of cycle 5 general lengths and corrected box estimates

13 December 2026. [Problem 142](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/142.lean) asks for relative-error equivalents. The draft (earlier working note) gives partial results. I have left it and its checker intact.

## Test outcome and prefix correction

The checker passed [1]–[4] and stopped at line 623, which incorrectly requires a positive defect. I ran [6] alone and it passed. I independently intersected the projected step intervals recursively, scaling the circle to 90 units. For prefix choices \([a_i,b_i)\) in lifted coordinates, append a new interval at j and intersect the current step interval with
\[
 \bigcap_{i<j}((a_j-b_i)/(j-i),(b_j-a_i)/(j-i)).
\]
For each j it suffices to try the two intervals translated by \(90t\), \(0\le t\le j\). The inequalities are strict since every right endpoint is excluded. For **each** of lengths 7 and 8, exactly six word/winding patterns survive at positive step. They are the two constant labels with zero or unit winding increments and the two alternating labels with winding on exactly the high-to-low transitions. All have zero defect and linear doubled fractional parts. The zero-step case is constant. Thus the original \(19/30\) support needs no layer at all.

For \(x\in[0,q^d)\), \(q^r g(u^{(r)}(x))=2x\bmod q^r\). Subtract the corresponding quantity at \(r-1\) and divide by \(q^{r-1}\). This gives exactly the low d digits of \(2x\bmod q^d\), each affine along a progression. Doubling itself may have carries. For instance, 25 doubles to 50 in base 45. The overflow is not necessarily affine on modular progressions, even in one layer. An example modulo 2025 is \(1126,115,1129,118,1132,121,1135\). Enumerating each ordered first pair of distinct allowed numbers in base 45 gives 11,628 seven-term progressions, of which 4,940 are on one layer. Hence the later assertion of over 5,000 on one layer also fails. For length eight the counts are 8,124 and 3,372. The separate \(31/48\) proposal passes the same interval test with defect \(p_1+p_5-2p_3\) at length seven. Its two additional words \(1110000,0000111\) each have defect one. Length eight again has six linear patterns.

## Four-term geometry

The numerical subtree closures and the arithmetic cancellations replayed. A tested winner's five largest volumes need not maximize that five-term objective over its whole node. The printed orbit counts describe the **imposed** sum constraints. The geometric inference that they exhaust the possibilities has a gap. The [translated nine-grid argument](../supplement/four_sharp_centered_product_bound.md) needs both radii \(>1/9\) in each differing coordinate. It inferred this from the full-occupancy caps \(1/6\), which may fail here. In D3, a permutation acts on the antipodal pair and its unique unpaired axis together. One cannot normalize an arbitrary witnessing axis to be the pair's unpaired axis. Thus the claimed universal D3 value \(137/729\) is unproved by this argument.

For an explicit failure of the pair premise in D2, use radii \((.24,.045,.001)\) and \((.045,.24,.001)\) for labels 1 and 2, and .001 everywhere else. Their radius sums on both differing axes exceed \(5/18\). In a modular three-term progression, an axis on which the endpoint labels differ requires the endpoint radii plus twice the middle radius to exceed \(1/2\). Thus bit 2 agrees at the ends. If both endpoints have tiny labels, the largest possible sum is .482. If they have labels 1 and 2, choose the differing coordinate where the middle radius is at most .045, obtaining at most .375. Thus the labels two positions apart coincide. Centered offsets now have integral second differences of absolute value below one, so are affine. Their squared norm gives a strict four-term defect whenever \(2h\ne0\). For the one-dimensional two-arc obstruction in §3.1, restrict to the fixed old coordinate and use the full-occupancy one-dimensional argument, including the period-three cap and the nine-grid cancellation. Merely exhibiting an alternating word does not force the bound.

### Replacement estimates

These internal computer-assisted bounds use only the five planar cancellation patterns and the weighted planar support calculation in [the existing verifier](../checks/six_adjacent_reduced_worker_profiles.py). Denote its result divided by 8100 by \(H(a,b,c)\) with corner weight a and leaf weights b,c. In each slice perpendicular to one chosen axis, taking the slice through its center gives the strict planar defect hypothesis. Thus H bounds weighted planar areas. Write \(u=36R\) for a width weight on the chosen axis. Its contribution is the planar area times \(u/18\). Adjacent pairs have \(u,v\le6,\ u+v\le10\) by the one-dimensional occupied-pair argument. To maximize a nonnegative convex increasing support bound it suffices to test \((4,6),(6,4)\), since any feasible pair is dominated by a convex combination of these two vertices.

**D2 gives \(\mu(T)\le236/1215<191/972\).** For the pair 1,2 the nine-grid proof gives a differing axis on which either the sum of weights is at most 10 or one weight is at most 4. By axis swap take it to be axis 0. If both weights are at most 6 then their sum is at most 10. Otherwise by exchanging the labels using translation by 3 in the binary label group, suppose label 2 has weight above 6. Then label 1 has weight at most 4. Label 2 must have radius at most \(1/6\) on axis 1. Otherwise on the diagonal in axes 0 and 1 the two offsets \(\pm1/6\) from center 2 and the center 1 give a forbidden order-three cycle. In the slice with labels \(6,2,4\), label 2 is the first leaf and axis 1 is its otherwise uncapped coordinate. Impose this extra upper bound there. The other slice has labels \(5,1,7\). The two cases give the respective maxima \(217/1215,236/1215\) in the replay below.

**D3 gives \(\mu(T)\le757/3645<803/3645\).** Each label has one axis without an adjacent partner. If some such radius is at most \(34/180\), choose that very axis. The label is the corner in its slice. Its weight is at most \(34/5\), and the opposite corner's at most 9. This gives \(3784/18225\). Otherwise choose any axis. In both planar slices each leaf has unpaired radius at least \(34/180\) on its free axis. Insert both lower bounds and take both corner weights 9. This gives \(757/3645\). In both cases the leaf weights across slices are paired as above. No universal antipodal-axis normalization is used.

Run this exact replay from the erdos142 directory. Each temporary change to the planar constraints is restored after evaluating a profile.

```python
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import six_adjacent_reduced_worker_profiles as M

@lru_cache(None)
def H(a,b,c,mode=0):
    xx,yy=M.X,M.Y
    def low(i):
        return (tuple(-x for x in M.unit(i)),-34)
    if mode==1:
        M.Y=tuple(sorted(yy+((M.unit(1),30),)))
    if mode==2:
        M.X=tuple(sorted(xx+(low(2),)))
        M.Y=tuple(sorted(yy+(low(1),)))
    try:
        return M.maximize((a,b,c))[0]/8100
    finally:
        M.X,M.Y=xx,yy

P=list(product((4,6),repeat=2))
d2=tuple(max((H(u,v,w,mode)+H(10-w,4,10-u))/18 for u,w in P)
         for v,mode in ((6,0),(9,1)))
d3=tuple(max((H(v,u,w,mode)+H(9,10-u,10-w,mode))/18 for u,w in P)
         for v,mode in ((Q(34,5),0),(9,2)))
assert d2==(Q(217,1215),Q(236,1215))
assert d3==(Q(3784,18225),Q(757,3645))
print(d2,d3)
```

## Remaining scope

The gluing inequality is valid. A crossing progression would have step at least Y, hence at most one term on the right and at least j consecutive terms on the left. The ratio comparison based on \(1/6\) can use the [fifth-root result](../supplement/cycle5_fifth_root.md) to replace 65 by 33, since logarithmic factors still permit any fixed exponent strictly between \(1/6\) and \(1/5\). A product ratio tending to zero does not force a prescribed adjacent ratio to converge to zero. For the cyclic product in §4 use the convention that every nonzero step is forbidden even if terms repeat. Reduce a putative progression modulo m first, then divide the residual progression by m. The length of the containing interval in the other product is \((2m-1)n-(m-1)\), whereas the constructed set has size \(r_k(m)r_k(n)\). The hypergraph deletion bound takes its minimum to be one when there are no edges. The test of gluing and codegrees covers only small examples. I did not independently replay the external sharp asymptotic constants or all source certificates.
