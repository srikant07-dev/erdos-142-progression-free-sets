# Independent review of cycle 5 and a repair by deleting low rows

13 December 2026. The [original question](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/142.lean) asks for relative asymptotics at each fixed order. This review of the proposed methods (earlier working note) gives a conditional improvement for order three and no unconditional exponent gain. The supplied checker (earlier working note) passed locally. It does not test Theorem 3.1 or the argument below.

## A sufficient energy condition for lower rank

Use cycle 1, §§3–6 (earlier working note), including its actual positive semidefinite kernel \(F(x-y)\) with Fourier coefficients \(W_g\ge0\), \(F(0)=1/a\le e^M\). Write \(H_{D,S}=\mathbb E_{D\times S} F(x-y)\), \(H_S=H_{S,S}\). Start with the **first** sift survivor \(X\) in §4. Then \(\log(|U|/|X|)=O(M^2)\) and
\[
 H_X\ge(1-2^{-12})(1-2^{-10})(1+1/32)>1.029 .
\]

From the current set \(S\) remove any point \(x\) with \(H_{\{x\},S}<(255/256)H_S\). A singleton cannot lose its point. For \(m=|S|\ge2\), the new mean satisfies
\[
 \frac{H_{S\setminus\{x\}}}{H_S}
 =\frac{m^2-2m H_{\{x\},S}/H_S+F(0)/H_S}{(m-1)^2}
 \ge 1+\frac{1}{128(m-1)}
 \ge \left(\frac{m}{m-1}\right)^{1/128}.
\]
Here \(F(0)\ge H_S\) by Fourier positivity and the last inequality is concavity. Telescoping gives a nonempty remaining set \(B\) with \(\log(|X|/|B|)\le128M\). For **every** nonempty \(D\subseteq B\), Cauchy–Schwarz on the vectors \((\sqrt{W_g}\,\mathbb E_D g)_g\) and their counterparts for \(B\) gives
\[
 H_D\ge H_{D,B}^2/H_B\ge(255/256)^2H_B>1+2^{-7}.
\]
This supplies a mean suitable for a fresh sift without assuming that popular pairs survive restriction.

Suppose \(D\subseteq B\) has \(\log(|B|/|D|)=O(M^2)\) and \(b=\log(|D+D|/|D|)=O(M^2)\). One sufficient hypothesis is
\[
 \mathcal E(B)=\#\{x+y=z+w\text{ in }B^4\}\ge |B|^3 e^{-u},
 \qquad 0\le u=O(M^2).
\]
Indeed [Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) gives a subset with log loss and log difference ratio \(O(1+u)\). Applying Plünnecke to the summand \(-D\) with base \(D\) bounds \(|D+D|/|D|\) by the squared difference ratio. Thus \(b=O(1+u)\).

Restart only the fixed-order repetitions of cycle 1 §4 at \(D\), leaving the ambient \(U,A'\) unchanged. The first input norm is at least \(H_D\). Every failure increases the next input norm by a factor greater than 256. If the last norm is \(\sigma\), the number of passes is \(O(1+\log\sigma)\), each costing \(O(M)\) in log size. The final set \(E\) satisfies (A) there and
\[
 h=\log(|U|/|E|)=O(M^2),\qquad
 \log K_E\le b+\log(|D|/|E|)\le b+O(M(1+\log\sigma)).
\]

Theorem 3.1's sampling argument works. Plünnecke–Ruzsa gives
\(|E+32(E-E)|\le K_E^{65}|E|\).
The empirical approximation on that set uses \(O(1+\log K_E)\) samples. Counting using \(E+E\) gives a shift set \(Y\subseteq E\) of log loss \(O(1+\log^2 K_E)\) inside \(E\). Every intermediate translate of \(E\) lies in the approximation domain. Only the phase test needs the regular parent \(U\). Both phase branches yield a fixed density increment and a factor at least \(c\sigma\) for an absolute \(c>0\). Thus the actual log gain \(s\) satisfies \(1+\log\sigma=O(s)\). The rank cost is
\[
 O\big(M(1+h)+1+h+\log^2 K_E\big)
 = O(M^3+b^2+M^2s^2).
\]
The additive ones cover \(h=0\). If the original sampling route is also tested, choose the lower rank before making the restriction. To keep the displayed bound in terms of the chosen gain, use the same final \(E,\sigma\) for both tests.

Over the whole path, \(\sum s\le M\), \(\sum s^2\le M^2\) and there are \(O(M)\) steps. Direct preparation increments add no rank. The resulting total rank is \(O(M^4+\sum b_t^2)\). For instance if the displayed energy hypothesis holds with \(u=O(M^{2-\eta})\) at every required stage, \(0<\eta\le1\), total rank is \(O(M^4+M^{5-2\eta})\). All phase lengths are polynomial and the total log-radius cost is \(O(M\log M)\). The cycle 1 stopping count then gives
\[
 \log N\ll M^{6-\min(1,2\eta)}\log M .
\]
**The energy hypothesis on the pruned sets has not been proved.** The argument gives no transfer of a lower energy bound on \(X\) to \(B\).

## Corrections to the original claims

* In Theorem 1.1 the contraction and signed-sum exclusion follow for the specified common-radius iteration, counting retained characters with multiplicity. Regularity does not require shrinking every old radius. In \(\mathbb Z/9\) use the character of order three and radius \(1/2\). The Bohr set is its kernel, stable under small dilations, and one may take both slices equal to that kernel. Signed-sum exclusion also does not preclude using old characters together with a residual frequency inside \(\Gamma\).
* Theorem 1.2 bounds exit costs provided local parameters use \(\max(2,L_t)\). Its cutoff calculation compares upper estimates. A lower bound on the cost of an individual expensive step gives no lower bound on their number. Theorem 2.1 and the threshold argument of Corollary 2.2 pass. \(W_g<M^{-C}\) is a polynomial threshold. Theorem 3.2 passes.
* The §3.3 counterexample puts zero on the entire extracted square. This violates \(F(0)=1/a\ge\sigma\). Its script checks only pair counts. The torus assertion needs a specified positive-measure model and a proof of its conditional concentration. In the checker \(R=\{0\}\) has every character in \(\Gamma_R\), whereas the stated basis test needs \(R=G\). Violating a density cap alone does not disprove a bound.
* Propositions 4.1 and 4.2 pass. In 4.1 the digit span is exactly \((B_{j+1}-1)/2\), so the asserted length need not be tight. In 4.3 a stopping proof must control the boundary loss and ensure distinct progression terms. For example, pigeonhole phases in \(O(dm/r)^d\) boxes (with an absolute constant inside the power). A box of more than \(m^2\) points gives a difference of order greater than \(m\) since at most \(\sum_{j\le m}j\) elements have order at most \(m\). With sufficiently fine boxes all first \(m\) multiples lie in the \(1/(400d)\) dilation. Averaging translations over the expanded parent then loses a factor below two by regularity. This gives the weaker stopping cost \(2\log m+d\log(Cdm/r)\), sufficient for the same order of the estimated budget. The numerical example does not establish necessity of that budget.
