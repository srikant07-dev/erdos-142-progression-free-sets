# A two-sided entropy bound for weighted sign moments

13 December 2026. Internal proof with independent checks. The former matrix argument (earlier working note) controlled degree at most three. This argument works in every degree and replaces the cubic cost \(p^{5/3}(\log p)^{1/3}\) by \(3p\). The application to a general stage of the density argument still has a coverage hypothesis.

## 1. Main inequality

Let the index set be finite. For every subset T in a finite nonempty family of subsets of size at most k, give a positive weight \(w_T\) and a complex coefficient \(c_T\). Allow the empty set. Let the \(\varepsilon_i\) be independent uniform signs. For even integer \(p\ge2\), define
\[
 B=\sum_T |c_T|^2/w_T,\qquad
 \Lambda=\max_{|S|\le k(p-1)}\sum_{T\subseteq S} w_T.
\]
Then
\[
 \boxed{\displaystyle
 \left\|\sum_T c_T\prod_{i\in T}\varepsilon_i\right\|_p
 \le 2^{k/2}\sqrt{B\Lambda}.}                              \tag{1}
\]
There are no disjointness conditions on the subsets. The linear dependence of the vertex budget on p is necessary for fixed positive k, even for degree one. With p singleton sets, all coefficients and weights one, the all-positive event shows the norm is at least \(p/2\). Thus for a fixed prefactor the vertex budget must be at least a constant times p.

### Entropy lemma

Use natural logarithms, finite random variables, and omit zero masses. Write H for Shannon entropy. All entropy inequalities used here follow from the chain rule and nonnegative relative entropy, the latter from Jensen. In particular if a variable X is supported on a set of total weight W with positive weights w, then
\[
 H(X)+\mathbb E\log w(X)\le\log W                             \tag{2}
\]
by comparison to the normalized weights.

Suppose U,V are two observations of X and \(Z=(X,D)\) augments X by one more variable D. Assume D is determined by X and U. Draw \(U',V'\) independently conditional on Z, from the original respective conditional laws given Z. Then
\[
 H(X\mid U)+H(X\mid V)-H(X)
 \ \le\ H(X\mid U',V')+H(D\mid X).                          \tag{3}
\]
Indeed \(H(X\mid U',V')=H(Z\mid U',V')\) by determinism. Conditional independence and preservation of both marginal pairs give
\[
 H(Z\mid U',V')=H(Z\mid U)+H(Z\mid V)-H(Z)+I(U';V').
\]
The two conditional terms are at least the corresponding conditional entropies of X. Expanding \(H(Z)\) proves (3). The observations are resampled conditional on the **full pair** \((X,D)\). Sampling them unconditionally or assuming they were independent in the original experiment would give different formulas.

### Proof of (1)

Expand the p-th absolute moment and take absolute values termwise. Only ordered lists \((T_1,\ldots,T_p)\) in which each vertex has even multiplicity remain. Let C be the sum of \(\prod_i |c_{T_i}|\) over such lists. We may assume \(C>0\), discard zero coefficients, and use the probability law proportional to these products. Thus
\[
 \log C=H(T_1,\ldots,T_p)+\sum_i\mathbb E\log |c_{T_i}|.
\]

For position i put \(X=T_i,\ U=(T_j)_{j<i},\ V=(T_j)_{j>i}\). Let D be the subset of X occurring in the union of U. Every element of \(X\setminus D\) occurs in V by even multiplicity. After the resampling of (3), every element of D still occurs in \(U'\), and every element of \(X\setminus D\) still occurs in \(V'\). The combined union has size at most \(k(p-1)\). Thus conditionally on \(U',V'\), the possible X have total weight at most \(\Lambda\). The resampled whole list need not have even multiplicities. Only the inclusion for X is used.

Apply (2) conditionally to the weight w, use \(H(D\mid X)\le k\log2\), and apply (2) to the original marginal of X with weights \(|c_T|^2/w_T\). This gives
\[
 H(X\mid U)+H(X\mid V)+2\mathbb E\log|c_X|
 \le \log\Lambda+k\log2+\log B .
\]
Sum over i. The two chain rules in opposite orders give \(2\log C\) on the left, proving (1). The argument needs only that each occurring vertex occur at least twice, so it bounds the larger positive list sum with no singleton vertex. The mask actually costs \(\sum_i H(D_i\mid T_i)\), which can be smaller than \(pk\log2\).

## 2. A more general test on relations

Here is a version that uses the actual family of frequency relations, with no prescribed vertex model. It helps specify the dependence of (1) on the alphabet used to describe an edge.

Let \(\mathcal R\) be any nonempty family of ordered p-tuples from a finite alphabet, with coefficients \(c_g\ne0\), weights \(w_g>0\), and the same B as above. Use the list law proportional to \(\prod_i |c_{g_i}|\) on this family, with total weight C. At each position i, choose any mark \(D_i\) determined by the current symbol X and the prefix U. The suffix is V. Suppose that for all paired observation values u,v the set of possible X in the recombined experiment can be included in an affordable set \(S_i(u,v)\) of symbols of w-mass at most L. Explicitly, a symbol g must be included whenever **for one and the same mark d** some list with \(X=g,D_i=d,U=u\) and some possibly different list with \(X=g,D_i=d,V=v\) both exist. Then
\[
 C^{2/p}\le B L\exp\left(p^{-1}\sum_i H(D_i\mid X_i)\right).    \tag{4}
\]
This is exactly the same proof. One may replace L by the geometric mean of the conditional mass bounds, taking expectations of their logarithms over the resampled observations at each position. No positivity of the coefficients' phases is needed for the bound on absolute contributions.

For example let the alphabet consist of characters and let the relation be \(\sum_i s_i g_i\in\Gamma\) with fixed signs \(s_i\), and \(\Gamma\) symmetric. Choose \(D_i=\sum_{j<i}s_j g_j\). The recombined current frequency still belongs to the sum of \(\Gamma\) and the signed span of the other \(p-1\) frequencies. But the conditional entropy price of this mark can be large. Thus **small rank for the other letters alone gives no general result**. Section 1 instead uses a mark of at most k bits even on long lists.

## 3. Consequence for the actual symmetric endpoint

Take the notation in cycle 2, Section 3 (earlier working note). In the assigned representations \(g=b_g+\sum_{i\in T_g}\pm\gamma_i\) now allow \(|T_g|\le k\) for arbitrary integer \(k\ge1\). Use that section's U, E, h, R, \(\Gamma\), Z, \(\ell\), and p, with \(b_g\in\Gamma\). Assume no nonempty signed sum on distinct generators of length at most kp lies in \((p+1)\Gamma\). Set
\[
 H=\sum W_g|\mathbb E_E g|^2,\qquad
 L_*=\max_{|S|\le k(p-1)}\sum_{g:T_g\subseteq S}W_g .
\]
For arbitrary positive \(W_g\) we have
\[
 H\le 4e^2\,8^k L_* .                                          \tag{5}
\]
In detail set \(a_g=W_g\overline{\mathbb E_E g}\) and \(f=\sum a_g g\). Given x distributed according to Z, independently draw unit phases \(\theta_i\) with densities \(1+\Re(\theta_i\overline{\gamma_i(x)})\) on their circles. The conditional mean of
\(\sum_g 2^{|T_g|}a_g b_g(x)\prod_{i\in T_g}\theta_i^{s_{gi}}\)
is \(f(x)\). In the even absolute moment all net exponents must lie in \(\{-1,0,1\}\) or the phase integral vanishes. A nonzero exponent vector produces a frequency outside \(\Gamma\) by separation, even after adding the p signed base terms. Their combined absolute contribution is at most \(2^{-\ell}(2^k\sum|a_g|)^p\). Its p-th root is at most \(2^k\sqrt{L_*H}\) since \(\ell\ge p\log_2(4|\mathcal F|)\) and \(\sum|a_g|\le\sqrt{|\mathcal F|L_*H}\).

Balanced terms are bounded by the sign moment with coefficients \(c_T=2^{|T|}\sum_{T_g=T}|a_g|\). Set \(w_T=\sum_{T_g=T}W_g\). Then \(B\le4^k H\) by Cauchy. Formula (1), conditional Jensen, and \(E\)'s domination by \(2e^h Z\) with \(p\ge h+2\) give
\(H\le e\|f\|_{p,Z}\le2e\, 2^{3k/2}\sqrt{L_*H}\).
This proves (5).

In the sixth-root iteration (earlier working note), choose p minimal even at least \(h+2\), hence \(p=O(M^2)\). Use the actual weights \(W_g=\beta|\mathbb E_{A'}g|^2\). If \(H\ge1+1/256\), repeat the capture as in cycle 2, Section 4 (earlier working note) with the original \(\ell\). While the captured mass is below \(1+1/512\), every repetition adds at least \(1/(2048e^2 8^k)\) new mass by (5). Impose chordal tolerance \(2^{-16}/k\) on each selected generator, and use regularity of R to control the base packet at tolerance \(2^{-16}\). A common regular radius smaller by a factor polynomial in \(k,d,M\) suffices since \(\log |G|=O(M^6)\) already follows in the interval embedding from the internally checked sixth-root proof. Total phase error is at most \(2^{-15}\), giving net density gain at least
\[
 (1-2^{-11})(1-2^{-15})^2(1+1/512)>1+2^{-12}
\]
by Parseval and taking a maximizing translate. Intersect and recenter the original prepared free set. Added rank is \(O(8^k k M^2)\). The same argument for J families covering disjoint portions of the frequencies costs \(O(J8^k k M^2)\), by taking the union of one maximizing list per family at each repetition. In all cases with \(J8^k k\) polynomial in M the log-radius cost per step is \(O(\log(2+(d+1)M))\).

For a bounded number of families of fixed degree at all nontrivial steps, total rank would be \(O(M^3)\), total log-radius \(O(M\log M)\), and the terminal diagonal comparison would give
\(D(N)\gg(\log N/\log\log N)^{1/4}\).
For \(J8^k k\ll M^{2-\eta}\) with \(0<\eta<1\) and \(O(M^{1-\eta})\) other steps using the existing \(O(M^4)\) rank bound, the same calculation gives \(D(N)\gg(\log N/\log\log N)^{1/(6-\eta)}\). **These global conclusions are conditional.** Formula (1) does not imply the required coverage. Nor does maximal dissociation by itself give bounded length representations.

[Finite tests](../checks/cycle3_counter.py) check the entropy construction and moments. The proof of (1) supersedes the prior degree limitation. No assertion about novelty is intended.
