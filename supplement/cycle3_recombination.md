# A necessary information cost on every remaining expensive step

13 December 2026. Working proof. This applies directly to the symmetric positive-gain proof of the sixth-root bound (earlier working note). It does not start with an assumption of low-degree representations. It measures recombination of a prefix and a suffix of one Fourier relation. The two pieces are allowed a new joint law. An expensive step forces a large information cost even for the best such law.

## 1. Statement and pruning

Use the actual \(A',\beta,a,U,E,h,\sigma,M\) after the inverse-moment sift in the [upper-bound argument](../paper/source/upper.tex), in particular \(h\ll M^2\) and \(1/a\le e^M\). Put
\[
 W_g=\beta|\mathbb E_{A'}g|^2,\qquad x_g=|\mathbb E_E g|.
\]
Then \(\sum W_g=1/a\) and \(\sum W_g x_g^2>1.006\) by (5) there and the lower bound for \(\sigma\). Fix \(0<\eta<2\), \(m=\lceil M^{4-\eta}\rceil\) and p the least even integer at least \(h+2\). We work for sufficiently large M. Take \(\ell=\lceil p(2M+20)\rceil\) and R a regular dilation of U at relative width between \(1/(800\ell(d+1))\) and \(1/(400\ell(d+1))\), where d is inherited rank. Write \(\Gamma\) for its half-spectrum. Let Z be the regular expansion of U by factor \(1+1/(400(d+1))\) in the sense of enlarging the radius of the original regular set, with the uniform law on this enlargement convolved with \(\ell\) independent uniforms on R. The enlargement need not itself be regular. Then \(\mu_E\le 2e^h Z\) and \(|\mathbb E_Z g|\le2^{-\ell}\) off \(\Gamma\).

Put \(r=p\) or more generally take any integer \(p\le r\le m/4\). Fix an integer coefficient bound \(1\le b\le M^{10}\). For a list J of at most r frequencies put
\[
 C(J)=\Gamma+\{\textstyle\sum_{j\in J} n_j j: |n_j|\le b,\ n_j\in\mathbb Z\}.
\]
Repeated indices are allowed. There is either a completed density increment with at most m extra frequencies and net factor \(1+2^{-12}\), or after discarding a set of W mass less than \(1+1/512\) there is a residual family T with
\[
 B=\sum_T W_g x_g^2>1/256,\qquad
 \max_{|J|\le r} W(T\cap C(J))\le \lambda=4r/m.               \tag{1}
\]
In the latter case the inequalities below hold. This pruning is deterministic. It does not require a representation of T or the entire spectrum in advance.

Indeed remove entire residual packets of mass above \(\lambda\) until the union reaches \(1+1/512\) or no such packet remains. One can initially omit symbols of zero \(W_g x_g\) without charging them or including them in the discarded set. In the first case at most \(\lfloor(1+1/512)/\lambda\rfloor+1\) lists suffice, using at most m frequencies. On a same-list dilation of R of relative width \(c/(d+1)\) its half-spectrum has phase deviation below \(2^{-16}\) for small absolute c, by the regular-translate comparison in the upper-bound argument. Impose tolerance \(2^{-16}/(rb)\) on the selected generators and use a common regular radius. Every selected packet has deviation at most \(2^{-15}\), so Parseval and convolution contraction give the net factor at least
\((1-2^{-11})(1-2^{-15})^2(1+1/512)>1+2^{-12}\).
Recenter the actual restricted free set. All log-radius costs are \(O(\log(2+(d+1)M))\), including preparation. Otherwise (1) follows by subtracting at most the removed mass from the original energy.

## 2. An explicit distribution of relations

On T let \(c_g=W_g\overline{\mathbb E_Eg}\), \(f=\sum_T c_g g\). Since \(\mathbb E_E f=B\), the p-th absolute moment under Z is at least \((B/e)^p\). Expand it with signs \(s_i=+1\) on the first half and \(-1\) on the rest. The contribution in absolute value outside \(\sum s_i g_i\in\Gamma\) is at most \(2^{-\ell}(\sum|c_g|)^p\le2^{-\ell}e^{Mp}\le (B/e)^p/2\). Thus summing products \(\prod_i|c_{g_i}|\) on just the indicated relations gives a total
\[
 C\ge (B/e)^p/2 .
\]
We pass to absolute weights only for this necessary condition after the lower estimate using the actual complex coefficients. Let P be the probability proportional to these products on those ordered relations. In particular the prescribed distribution depends on the actual prepared sets and on the actual pruning. At each position i write \(X_i=g_i\), \(U_i=(g_j)_{j<i}\), \(V_i=(g_j)_{j>i}\).

## 3. Information test with independent choices at each position

For each i we may choose **any** new joint law of \(X_i,U_i',V_i'\) preserving both \((X_i,U_i)\) and \((X_i,V_i)\) marginal laws of P. There is no consistency requirement between different i. Choose an arbitrary list \(J_i(u,v)\) of at most r frequencies from the pair of observations. There is no requirement they belong to that pair. The list must be fixed by u,v alone. Write
\[
 e_i=\Pr[X_i\notin C(J_i(U_i',V_i'))],\quad
 I_i=I(U_i';V_i'\mid X_i),\quad
 N_i=I(U_i';V_i').
\]
All informations use natural logs and the new law. Write \(\bar e=p^{-1}\sum e_i\), \(H_2\) for binary entropy in nats. Then
\[
 \boxed{\quad
 \frac1p\sum_i(I_i-N_i)
 + H_2(\bar e)+\bar e\log(1/(a\lambda))
 \ \ge\ \log(B/\lambda)-2-2\log2/p .
 \quad}                                                     \tag{2}
\]
In particular for \(r=p\) every perfect recovery of packet membership costs on average at least \((2-\eta)\log M-O(1)\) in **conditional** mutual information. In the independent recombination given \(X_i\) every rule has \(\bar e\gg_\eta(\log M)/M\) for sufficiently large M. The theorem is about a quantitative lower bound on failure, with no claim that this probability tends to one.

To prove (2) note the exact identity
\[
 H(X_i\mid U_i)+H(X_i\mid V_i)-H(X_i)
 = H(X_i\mid U_i',V_i')+I_i-N_i.
\]
It follows by expanding the four mutual information terms, and needs just the two marginals. Conditionally on the new observations, split the alphabet into success and failure. By the entropy inequality for a weight of bounded mass, the successful part uses \(\lambda\), the other part at most \(1/a\). Averaging and using concavity gives
\[
 H(X_i\mid U_i',V_i')+\mathbb E\log W_{X_i}
 \le \log\lambda+H_2(e_i)+e_i\log(1/(a\lambda)).
\]
An empty part is ignored. Also
\(H(X_i)+\mathbb E\log(|c_{X_i}|^2/W_{X_i})\le\log B\).
Add the bounds, use the identity, and sum both entropy chain rules to get
\[
 2\log C\le p(\log B+\log\lambda+H_2(\bar e)+\bar e\log(1/(a\lambda)))+\sum_i(I_i-N_i).
\]
The lower bound on C proves (2). When \(r=p\), \(p=O(M^2)\) implies the stated logarithmic lower bound. As \(\log(1/(a\lambda))\le M+4\log M+1\), independent recombination gives the asserted failure bound even on dropping the nonpositive terms. All quantities remain finite on the indicated domains.

## 4. A fractional sufficient test

The original law gives perfect recovery by using the list of all other letters and coefficients \(\pm1\), but can have large \(I_i\). One can try to reduce it by allowing many certificates. For fixed i and symbol g let a finite random label D have any reference law \(\rho_g\). Each label d specifies sets of possible prefixes and suffixes, a rectangle \(A_{g,d}\times B_{g,d}\). On every pair in this rectangle require \(g\in C(J_i(u,v))\) for the same decoder list rule across all g,d. For every original triple \(g,u,v\) define
\[
 t_i(g,u,v)=\Pr_{d\sim\rho_g}[u\in A_{g,d},\ v\in B_{g,d}].
\]
If these numbers are all positive then
\[
 \frac1p\sum_i \mathbb E_P \log(1/t_i)\ge \log(B/\lambda)-2-2\log 2/p.     \tag{3}
\]
The left side uses the original relation law. In particular high-probability coverage under an assumed product law on the two observations would not justify the same claim.

To see (3), choose d conditionally on the original triple by restricting \(\rho_g\) to the successful labels and normalizing. The relative entropy of this conditional law to \(\rho_g\) is \(\log(1/t_i)\). Averaging gives \(I(D;U_i,V_i\mid X_i)\) plus the nonnegative average divergence of \(D\mid X_i\) to its reference. Resample the two observations independently conditional on \(X_i,D\). They remain in the rectangle, so \(e_i=0\). Conditional data processing bounds \(I_i\) by \(I(U_i;D\mid X_i)\) and hence by the preceding average. This proves (3). The [entropy mask](cycle3_entropy.md) is a deterministic special case on the sign cube.

An explicit arithmetic choice is to use \(J_i(u,v)\) consisting of the other letters, \(b=1\). For each g choose any distribution on frequency indices z. Label z certifies that the signed span of u contains z and the signed span of v meets \(\Gamma-s_i g-z\). For an original pair, the prefix sum always works. One can do better if many other splits work with substantial common reference mass. The best reference may depend on g, but not on the two observations. The atom at the true prefix sum need not be large.

## 5. Consequence and limitations

If on all but \(O(M^{1-\delta})\) expensive stages one can violate (2) or (3) on every possible output of the pruning with \(r=p\), the cheap move is forced there. For example it suffices that the left side of (3) is at most \((2-\eta-\epsilon)\log M\) with fixed \(\epsilon>0\). Charging actual restrictions gives total rank \(O(M^{5-\min(\eta,\delta)})\), log radius \(O(M\log M)\), and the corresponding conditional exponent \(1/(6-\min(\eta,\delta))\) on \(\log N/\log\log N\) by the diagonal count (2) in that argument. This is independent of the fixed-order clipped proof.

The new necessary condition is about the internal laws of a single stage. Information in different stages is not added or credited to the path. It remains open whether the required decoding price is feasible repeatedly for actual progression-free sets. The [finite checks](../checks/cycle3_recombination.py) test the identities and a nontrivial gap between couplings.
