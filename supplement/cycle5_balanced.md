# Carry cancellation with any finite number of labels

13 December 2026. Internal result for three terms. This addresses a limitation of the local sign argument (earlier working note). Allow negative defects and require the label counts to agree only after combining many coordinates. Even this relaxation has a sharp half-density threshold for independent coordinates with the same alphabet.

## Statement

Take a measurable alphabet A in the circle, with measurable labels in \(\{1,\dots,r\}\) and a real representative g whose law on A has no atoms. Alternatively take A in a finite abelian group of odd order q with g injective there. A coordinate is an ordered triple \(x,y,z\in A,\ z=2y-x\). A list of coordinates is balanced when the histograms of labels on the first, middle and last entries coincide. A failure means at least one coordinate has \(\Delta g=g(x)+g(z)-2g(y)\ne0\).

Write \(\alpha\) for ambient probability of A. Define
\[
 (\tau,\rho)=
 \begin{cases}
 (1/2,(\alpha-1/2)_+^2)&\text{on the circle},\\
 (\lceil q/2\rceil/q,\lfloor(2|A|-q)_+^2/4\rfloor/q^2)&\text{in the finite case}.
 \end{cases}
\]
When \(\alpha>\tau\), there is a balanced failure of length \(s\le B(r)=r2^{r-1}\), with \(B(2)\) improved to 3. Indeed one can prescribe s oriented label words and the sign test \(\Delta g<0\) or \(\Delta g\ge0\) for each, with at least one negative. For s independent uniform ambient pairs \((x,y)\), the chance of satisfying all these prescriptions with all three entries in A is at least \((\rho/(2r^3))^s\).

This includes the binary half label and \(g(u)=2u\bmod 1\) on the circle or odd cyclic grids. The threshold is sharp there. Initial half intervals (the first \(\lceil q/2\rceil\) residues on an odd grid) have ordinary midpoint relations and affine doubled representatives.

## Proof

For every real score h on labels, order A by the pair (score,g). For a middle y whose strictly lower set is D, all \(x\in D\cap(2y-D)\) have
\[
 \Delta h<0\quad\text{or}\quad \Delta h=0,\ \Delta g<0.
\]
These events have total ambient pair probability at least \(\rho\). On the circle the lower rank is uniform on \([0,\alpha]\) under normalized A by exchangeability and absence of ties, as in the rank proof (earlier working note). Integrate \((2t-1)_+\) over that interval with unnormalized measure. In the finite case the j-th point in increasing order contributes at least \((2j-q-1)_+\) pairs since both reflected sets omit the middle. Summing gives the displayed floor.

Group the pairs into at most \(2r^3\) classes by their ordered labels \(i,j,k\) and the bit \(b=1_{\Delta g<0}\). Discard classes of ambient mass below \(\rho/(2r^3)\). This removes strictly less than \(\rho\). For each remaining class set \(v=e_i+e_k-2e_j\) in \(\mathbb R^r\). The inequalities
\[
                   h\cdot v\ge b
\]
are infeasible, since any solution would exclude the event above on every retained class. Farkas' lemma gives a nonnegative combination of the v columns summing to zero with strictly positive weight on negative-tagged classes. Normalize its coefficients to sum to one.

Maximize the negative-tag weight over these normalized zero combinations and take a vertex. If its support has t columns, their rank is \(t-1\). Indeed a smaller rank permits a nonzero perturbation of both signs preserving the sum and the zero combination. Since every column sums to zero, \(t\le r\). Choose \(t-1\) independent rows on these columns. The signed maximal minors span the kernel and can all be taken positive by a common sign. For \(t=1\) take the coefficient one. Each minor is at most \(2^{t-1}\) in absolute value. Expand each column as \((e_i-e_j)+(e_k-e_j)\). Each incidence minor has absolute value at most one by expansion on a column having at most one nonzero entry, or is zero because all columns sum to zero. Hence there is a positive integer combination of length at most \(t2^{t-1}\).

Make an undirected edge between the two endpoint labels for each occurrence in that combination. Loops count twice. At each label the degree equals twice the number of middle occurrences. Orient an Euler circuit in each nonempty component. The two endpoint histograms now each equal the middle histogram. Reversal preserves both the tag and the class mass since \((x,y)\mapsto(2y-x,y)\) preserves measure. Independent draws in these oriented classes give the claimed product bound.

For binary labels a negative-tag class of zero label defect works alone. Otherwise the combination includes a negative-tag class of nonzero defect and a class of opposite sign, with magnitudes in \(\{1,2\}\). Match them in the least positive integer ratio, of total size at most three, and orient as above. Three is necessary in general. In \(\mathbb Z/3\), label 0,1 alike and 2 differently, and take \(g=(0,2,1)\) in residue order. Nonconstant triples have label defect 1 or −2, so a balanced list containing one needs at least three. The three cyclic rotations of \((0,1,2)\) work.

## Consequence for one prescribed histogram

In \(A^d\) retain **all** words with one prescribed histogram of labels. Suppose every modular progression in this set becomes coordinatewise affine under g. Ignore empty layers. Call a label frequent when its prescribed count is at least \(B(r)\). The alphabet consisting of the frequent labels has ambient mass at most \(\tau\). Otherwise apply the theorem to this subalphabet and append constant triples of the appropriate labels to fill the histogram. The result is a forbidden progression inside the layer.

At most \(K=r(B(r)-1)\) positions use other labels. Consequently the layer has ambient product measure at most
\[
 \sum_{i=0}^{\min(K,d)}\binom di\tau^{d-i}\le (K+1)(2d)^K\tau^d
 \quad(d\ge1).
\]
Even a union of such safe layers has the same upper exponential rate for fixed r, since there are at most \((d+1)^r\) histograms. For growing r the same conclusion holds if \(r^2 2^r\ln(2d)=o(d)\), for instance \(r\le(1-\epsilon)\log_2 d\) for fixed \(\epsilon>0\). Any deterministic additive statistic on labels is constant on each histogram, so any set selected purely by such statistics is also covered if every retained progression becomes affine.

The proof uses independent coordinate choices and arbitrary constant padding. It places no such restriction on compatible nested prefixes of actual integers, subsets further thinned within a histogram, or the [state-dependent tower](cycle5_terminal.md). It does not bound unrestricted \(r_3\).

[Finite tests](../checks/cycle5_balanced.py) search by the two histogram differences directly. They check all supports above threshold and labelings on odd cyclic grids through 9 for two labels and through 7 for three, with \(g(x)=2x\bmod q\). Results (earlier working note) include the sharp binary example. The estimates for arbitrary r and the continuous case use the proof above.
