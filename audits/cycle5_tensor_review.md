# Independent check of the tensor concentration argument for triples

> Historical review. Quoted wording, line numbers and command paths refer to the reviewed revision. See the [equation crosswalk and current checks](../VERIFICATION.md#equation-crosswalk). This alternative uses \(\epsilon=2^{-60}\), zero-based indexing and \(10\epsilon\). The published schedule uses \(2^{-44}\), starts the harmonic loop at 1 after the initial sift, and uses \(5\epsilon\).

13 December 2026. Internal mathematical review of the proposed argument, with an alternative two-sided sift and a smaller schedule of moment orders. The argument below assumes only the preparation, Bohr regularity and local phase lemma from cycle 1 (earlier working note), together with the one-difference sampling lemma from cycle 2 (earlier working note), §1. Their use is specified below. The [original problem](https://www.erdosproblems.com/142) and [formal statement](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/142.lean) ask for an asymptotic equivalent. The result here is an upper bound for \(r_3\). It has no matching lower bound, and the proof has no external review or formal verification yet.

**Finding.** I find no obstruction to the proposed fifth-root argument. In particular the order used to test the output must be the order used to define the next input. With a slightly different schedule one obtains
\[
        \log N\ll M^5(\log(2M))^2,\qquad
        M=\max\{2,\log(2(2N+1)/|A_{\rm initial}|)\}.
\]
Equivalently for all sufficiently large \(N\),
\[
 r_3(N)\le N\exp\!\left(-c\left(\frac{\log N}{(\log\log N)^2}\right)^{1/5}\right)
\]
for an absolute \(c>0\). Indeed, if \(M>\log N\) the implication already holds, and otherwise \(\log(2M)\ll\log\log N\).

## 1. Input and survivor accounting

Use the notation of cycle 1. Write \(\mathbb E_X\) for the uniform mean on a nonempty finite set \(X\), and use independent samples for every repeated index. At a nonterminal stage either preparation already yields a fixed increment, or we have the normalized autocorrelation
\[
 F=\beta(\mu_{A'}\circ\mu_{A'}),\qquad 0\le F\le 1/a,
\]
where \(\mu_{A'}\) has mean one, \(a=|A'|/|B_1|\), \(\beta=|B_1|/n\), and \(a\ge(1-2^{-11})\alpha\) for current relative density \(\alpha\). In particular \(\log(1/a)=O(M)\). We need a nonempty common endpoint \(X_0\subset U\), where \(U\) is the regular set of cycle 1, such that
\[
 \log(|U|/|X_0|)=O(M^2),\qquad \mathbb E_{x,y\in X_0} F(x-y)\ge1+2^{-7}.
\]
This is exactly the output of the **first** sift of cycle 1, §4, at order \(16p_{\rm init}+l_0=O(M)\). Do not use the later 256-fold test of that section. Here \(A'\), \(F\), \(U\), and all auxiliary Bohr sets are kept fixed while further sifts are tried.

For a nonempty \(X\subset U\) and positive integer \(q\), let \(\sigma=\|F(x-y)\|_{L^q(X^2)}>0\). Draw \(q\) independent uniform shifts of \(A'\), let \(E\) be their common intersection with \(X\) and write \(s=|E|/|X|\). A fixed pair \(x,y\) survives with probability \((a^2\beta F(x-y))^q\). Then \(\mathbb Es^2=(a^2\beta\sigma)^q\), \(\mathbb Es=(a\beta)^q\). Under the probability tilt \(s^2/\mathbb Es^2\), empty sets have zero weight. Every pair in \(E\) has positive \(F\) because at least one translate of \(A'\) contains both points. By expanding the pair average and cancelling the survival bias,
\[
 \mathbb E_{\rm tilt}\frac1s=(a\sigma)^{-q},
 \quad
 \mathbb E_{\rm tilt}\mathbb E_{x,y\in E}\left(\frac{\sigma}{F(x-y)}\right)^q
   =\Pr_{x,y\in X}[F(x-y)>0]\le1.
\]
Thus some actual \(E\) satisfies both \(s\ge(a\sigma)^q/4\) and the negative moment bound \(\mathbb E_{E^2}(\sigma/F)^q\le4\), by Markov. This latter version controls every lower tail simultaneously.

Put \(\epsilon=2^{-60}\). For \(j\ge0\), let \(q_j\) be the least even integer at least
\[
         \max\left\{128/\epsilon,\ \frac{M}{(j+1)\log(2M)}\right\}.
\]
At trial \(j\), take \(X=X_j\), \(q=q_j\), \(\sigma=\sigma_j\), and choose a survivor as above. Stop if
\[
            \|F\|_{L^{q_{j+1}}(E^2)}\le(1+\epsilon)\sigma_j,
\]
where \(F\) always acts on the difference. Otherwise set \(X_{j+1}=E\). The new input \(\sigma_{j+1}\) then exceeds \((1+\epsilon)\sigma_j\) **by definition**. Checking the output at \(q_j\) would not suffice for this implication. Since \(\sigma_0\ge1+2^{-7}\) and \(\sigma_j\le1/a\), there are \(O(M)\) failures, with the implied constant allowed to depend on the fixed \(\epsilon\). Each trial costs at most \(q_j\log(1/a)+\log4\) in log size. The harmonic sum gives \(\sum_{i=0}^j q_i=O(M)\), including the constant floor and rounding. Consequently the terminal \(E\) has
\[
    h=\log(|U|/|E|)=O(M^2),\qquad \sigma=\sigma_j\ge(1+2^{-7})(1+\epsilon)^j.
\]
The initial high-order sift is separate, so the smaller \(q_0\) causes no loss in the initial lower bound.

## 2. Two-sided concentration and tensor Cauchy–Schwarz

At the stopping trial let \(Q=q_{j+1}\), \(p\) the greatest even integer at most \(\epsilon Q\). Then \(128\le p\), \(\epsilon Q/2\le p\le\epsilon Q\), and \(Q\le q_j\). Put \(Z=F/\sigma\) on \(E^2\). Our bounds give \(\mathbb E Z^{-q_j}\le4\) and \(\|Z\|_Q\le1+\epsilon\). Maximizing \((1-z)^p z^{q_j}\) for \(0<z\le1\), and \((z-1)^p z^{-Q}\) for \(z\ge1\), respectively, yields
\[
 \|(1-Z)_+\|_p\le4^{1/p}\frac{p}{p+q_j}\le 2\epsilon,\quad
 \|(Z-1)_+\|_p\le(1+\epsilon)^{Q/p}\frac pQ\le e^2\epsilon.
\]
Thus \(\|F-\sigma\|_p\le10\epsilon\sigma\) and \(\|F\|_p\le(1+\epsilon)\sigma\).

Use the real Hilbert space of functions on the group with normalized inner product. Write \(v_x(z)=\sqrt\beta\,\mu_{A'}(z+x)\). Then \(\langle v_x,v_y\rangle=F(x-y)\) and translation \(T_w\) maps \(v_x\) to \(v_{x+w}\) isometrically. For \(x,x',y\) independent uniform in \(E\) the moment
\[
 \mathbb E|\langle T_w(v_x-v_{x'}),v_y\rangle|^p
 =\big\langle T_w^{\otimes p}\mathbb E_{x,x'}(v_x-v_{x'})^{\otimes p},
                        \mathbb E_y v_y^{\otimes p}\big\rangle
\]
uses evenness and independence. The squared norm of the first tensor mean is the \(p\)-th moment of
\[
 F(x-z)-F(x-z')-F(x'-z)+F(x'-z')
\]
for four independent points of \(E\). The four constants \(\sigma\) cancel. Minkowski bounds this norm squared by \((40\epsilon\sigma)^p\). The other squared norm is at most \(((1+\epsilon)\sigma)^p\). Hence the original \(L^p\) norm is at most \(\sqrt{40\epsilon(1+\epsilon)}\,\sigma\), uniformly in fixed \(w\). The same applies when changing \(y\) instead of \(x\), by the adjoint translation. Comparing to an independent pair one coordinate at a time and using Jensen gives
\[
 \|F(x-y+w)-H(w)\|_{L^p(E^2)}
   \le2\sqrt{40\epsilon(1+\epsilon)}\,\sigma
   <2^{-25}\sigma,\qquad H(w)=\mathbb E_{x,y\in E} F(x-y+w).
\]
The norm estimate uses only unshifted \(E^2\) information on the right. There is no union over shifts and no requirement that \(E\) be invariant under them.

## 3. From rare events to a density increment

Take \(P=\{F\ge(1-2^{-12})\sigma\}\). The unshifted deviation bound and Markov give \(\Pr_{E^2}[x-y\notin P]\le(10\epsilon 2^{12})^p<2^{-12}\). Use the regular \(S\subset U\) and expansion \(W\) of cycle 1, §5. They satisfy \(E+S-S\subset W\) and \(|W|,|E+S|\le 2|U|\). Apply cycle 2, §1 with \(b=p,\delta=1/16\) to get \(Y\subset S\) with
\[
 \log(|S|/|Y|)=O\left(1+h+(1+h)^2/p\right),\qquad
 \Pr_{E^2}[x-y+w\in P]\ge e^{-p}\quad(w\in Y-Y).
\]
If \(H(w)\) falls short of the threshold, the \(L^p\) norm of the deviation is at least \(e^{-1}\) times the shortfall. Thus \(H(w)\ge(1-2^{-12}-2^{-22})\sigma\) on \(Y-Y\), while \(H(0)\le(1+\epsilon)\sigma\).

The Fourier coefficients \(c_g=\beta|\mathbb E_{A'}g|^2|\mathbb E_Eg|^2\) of \(H\) are nonnegative. Averaging over independent \(t,t'\in Y\) yields
\[
 \sum_g c_g(1-|\mathbb E_Yg|^2)\le(\epsilon+2^{-12}+2^{-22})\sigma.
\]
Consequently at most \(\tfrac43(\epsilon+2^{-12}+2^{-22})\sigma\) of the mass is outside the half-spectrum of \(Y\). Apply the local phase lemma of cycle 1, §6 with \(J=Y\), parent \(S\), threshold \(1/2\), tolerance \(2^{-12}\). On the resulting regular \(V\), every frequency of that spectrum has average of modulus at least \(1-2^{-12}\). Since \(H(0)\) is at least the mean over \(Y-Y\), the nonnegativity gives
\[
 \mathbb E_{v,v'\in V}H(v-v')\ge
 (1-2^{-12})^2\left(1-2^{-12}-2^{-22}-\tfrac43(\epsilon+2^{-12}+2^{-22})\right)\sigma
 \ge (1-2^{-9})\sigma .
\]
This double average equals \(\beta\|\mu_{A'}*\mu_E*\mu_V\|_2^2\). The convolved function is nonnegative of mean one, so the result is at most \(\beta\|\mu_{A'}*\mu_V\|_\infty\). A translate of \(V\) therefore has relative \(A'\)-density at least \(a(1-2^{-9})\sigma\). Retain the actual restricted set there and recenter it. The gain relative to \(\alpha\) is at least
\[
 (1-2^{-11})(1-2^{-9})(1+2^{-7})(1+\epsilon)^j
 \ge(1+2^{-12})(1+\epsilon)^j.
\]
Thus its logarithm is \(\gg 1+j\), with an absolute, possibly very small, multiplier. The use of \(V-V\) avoids any sign ambiguity at uncontrolled frequencies.

## 4. Radius and rank

The phase lemma adds \(O(1+h+(1+h)^2/p)\) characters, at most \(O(M^3\log(2M)(1+j))\) because \(p\gg M/((1+j)\log(2M))\). It keeps the halved inherited list. Along a chain, the sum of \(1+j\) over completed sift stages is \(O(M)\) by the actual log gains. Preparation-only increments also total \(O(M)\) in number. Thus rank is \(O(M^4\log(2M))\). Every new regularization, including the auxiliary scales of the local phase lemma, costs \(O(\log(2M))\) in log radius per completed stage, because rank and the local number of new frequencies are polynomial in \(M\). Failed trials restrict only \(X\), leaving all radii fixed. The terminal diagonal bound and Bohr volume estimate from cycle 1 therefore give \(\log n=O(M^5\log^2(2M))\). Embed in the odd group of order \(2N+1\) as there.

The proof requires a common survivor, a positive definite kernel given by actual autocorrelation, and a next-order stopping test. A general test set with the same unshifted popularity would not imply the tensor estimate. The rare-sampling step is used on only one difference, so no telescoping of exponentially small probabilities is needed.
