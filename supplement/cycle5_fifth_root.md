# A fifth-root upper estimate for three-term progression-free sets

14 December 2026. Internal mathematical proof for review. No outside refereeing, end-to-end formal verification or claim of priority. The [original question](https://www.erdosproblems.com/142) asks for asymptotic equivalents at all fixed lengths. This manuscript addresses the upper estimate for length three only.

**Theorem.** There is an absolute \(c>0\) such that for all sufficiently large integers \(N\),
\[
 r_3(N)\le N\exp\left(-c\left(\frac{\ln N}{(\ln\ln N)^2}\right)^{1/5}\right). \tag{1}
\]
Embed the interval in the cyclic group of order \(2N+1\). More precisely, in any finite abelian group of odd order \(n\) a nonempty set of density \(\alpha_0\) with only constant three-term progressions satisfies
\[
 \ln n\ll M^5\ln^2(2M),\qquad M=\max(2,\ln(2/\alpha_0)).
\]

The starting points are [Raghavan, v3](https://arxiv.org/html/2603.27045v3), our sixth-root proof (earlier working note), the one-difference sampling estimate (earlier working note), higher-order stopping (earlier working note) and the tight-sift idea of A3 (earlier working note). The other claims in that last draft are not inputs. We give the full argument below. The crucial step is to turn high-probability concentration on one square into concentration about **each translated mean**. This allows an exponentially small success probability in the sampling argument. We never need a long sum of the sampled shifts.

## 1. Conventions and regular neighborhoods

Write the dual additively, so \((g+h)(x)=g(x)h(x)\). We identify a probability with its density relative to uniform measure. The norm \(\|f\|_{p,\nu}\) uses probability \(\nu\), uniform by default. Use uniform probability on the group, Haar-normalized convolution, \(\mu_D=1_D/\mathbb P(D)\) and \(f^\circ(x)=f(-x)\) for real functions. Expectations indexed by sets use independent uniform draws unless stated otherwise. We use \(\langle f,g\rangle=\mathbb E_x f(x)\overline{g(x)}\) and its induced norm. Fourier coefficients are \(\widehat f(g)=\mathbb E_x f(x)\overline{g(x)}\). We use Fourier inversion, character orthogonality, Parseval, and the convolution formula on finite abelian groups.

A Bohr set of radius \(r\) and rank \(d\) is given by \(|1-g(x)|\le r\) for a list of \(d\) characters including the trivial one. We keep \(0<r\le1,\ d\ge1\). Subscripts multiply the radius, with the same defining inequalities even when the dilated radius exceeds one. By the triangle inequality \(B_s+B_t\subset B_{s+t}\), and each is symmetric. The map \(x\mapsto2x\) is bijective. The image \(2B\) uses the characters \(x\mapsto g(x/2)\), with the same radius, size and regularity. This is distinct from doubling the radius. Partitioning each phase circle into \(\lceil 2\pi/r\rceil\) arcs and subtracting a fixed element of the largest occupied joint cell gives \(|B|\ge n(r/8)^d\).

Regularity means \(\left||B_{1+u}|/|B|-1\right|\le100d|u|\) for \(|u|\le1/(100d)\). At any prescribed radius \(r\le1\) we can choose a regular radius in \([r/2,r]\). Here is a proof for these constants. For \(|1-e^{it}|\le2r,\ |t|\le\pi\), one has \(|t|\le\pi r\). Partition the parameter interval \([-\pi r,\pi r]\), including when \(r=1\), into at most 26 intervals of length at most \(r/4\). Subtracting within each occupied joint cell shows \(|B_2|\le26^d|B_{1/4}|\). Thus \(t\mapsto\ln |B_{\exp t}|\) is nondecreasing with variation at most \(d\ln26\) on \([-\ln4,\ln2]\). If every \(t\in[-\ln2,0]\) were bad, for each there would be a segment from \(t\) to \(t+\ln(1+u)\) of length \(l\) with variation \(>60d\,l\). Indeed put \(x=100d|u|\le1\). For positive \(u\) use \(\ln(1+x)\ge x\ln2\) and \(l\le u\). For negative \(u\) use \(-\ln(1-x)\ge x\) when \(x<1\) and \(l\le |u|/0.99\). A negative test at \(x=1\) cannot fail. Enlarge each to an open interval of length \(2l\) with the same center, still within the variation domain since \(2l\le2/99<\ln2\). Take a finite subcover, then greedily choose longest remaining disjoint intervals, removing all that intersect each chosen one. Triple expansions of the chosen intervals cover the original domain of length \(\ln2\), but have total length at most \(6\ln26/60<\ln2\). This contradiction proves the assertion.

## 2. Obtaining the correlation moment

At a stage a nonempty free set A lies in regular \(B\) with relative density \(\alpha\ge\alpha_0\). Start with the entire group. Every completed restriction will have net density factor at least \(1+2^{-12}\) relative to \(\alpha\), including preparation. The child consists of the actual points in the chosen translate, recentered.

Put \(\lambda=10^{-12}/(d+1)\). Choose regular \(B_1^*,B_2^*\) by two successive relative dilations in \([\lambda/2,\lambda]\). Thus \(B_2^*\subseteq(B_1^*)_\lambda\subseteq B_1^*\). Here stars distinguish these two names from radius multipliers. If either has a translate of relative density at least \((1+2^{-12})\alpha\), complete the step there. Otherwise average both relative densities over centers in \(B_{1+\lambda}\). Each mean is \(\alpha|B|/|B_{1+\lambda}|\), by containment. At a center \(x_0\in B_{1+\lambda}\) attaining at least their mean sum, each is at least \((1-2^{-11})\alpha\) by the individual caps and regularity. Replace \(A\) by \(A-x_0\) and put
\[
 A'=A\cap B_1^*,\quad a=|A'|/|B_1^*|,\quad \beta=|B_1^*|/n,\quad
 D=2B_2^*,\quad C=2(A'\cap B_2^*),\quad \gamma=|C|/|D|.
\]
In particular \(a,\gamma\ge(1-2^{-11})\alpha\) and \(\ln(1/a),\ln(1/\gamma)\le M\).

If \(\langle\mu_{A'}*\mu_{A'},\mu_C\rangle\ge1/(2\beta)\), counting ordered pairs in \(A'^2\) with sum in \(C\) gives at least \(a^2\gamma |B_1^*||B_2^*|/2\) pairs. Each is diagonal by freeness. There are at most \(a|B_1^*|\), so
\[
 |B_2^*|\le2/(a\gamma). \tag{2}
\]
Stop in this case.

Otherwise let \(U\) be a regular dilation of \(D\) at relative scale in \([\lambda/2,\lambda]\) and \(\nu=\mu_U^\circ*\mu_U\). The sets \(D\) and \(\operatorname{supp}\nu\) lie in \((B_1^*)_{4\lambda}\), since \(|1-g(x)|\le2|1-g(x/2)|\), and \(\operatorname{supp}\nu\subset D_{1/(400d)}\). Set \(B_0^*=(B_1^*)_{1+10^{-8}/d}\), \(\beta_0=|B_0^*|/n,\ u=\beta/\beta_0\in[(1+10^{-6})^{-1},1]\), and \(f=\mu_{A'}-\mu_{B_0^*}\). On \(D\) and the support of \(\nu\), each cross term of the sum convolution or correlation with \(A'\) and \(B_0^*\) equals \(1/\beta_0\) by containment. The self convolution of \(B_0^*\) there lies between \(\beta/\beta_0^2\) and \(1/\beta_0\), using \(B_1^*\) in the overlap.

Consequently \(\langle\beta(f*f),\mu_C\rangle<1/2-u<-3/8\). Choose the least even \(p_0\ge2\) with \(\gamma^{-1/p_0}\le3/2\). Hölder gives \(\|\beta(f*f)\|_{p_0,D}\ge1/4\), and \(p_0=O(M)\). By regularity and containment,
\(\mu_D\le2\mu_{D_{1+1/(400d)}}*\nu\).
For every translate the integral of \((f*f)^{p_0}\) against translated \(\nu\) is bounded above by the integral of \((f^\circ*f)^{p_0}\) against \(\nu\). Indeed the absolute Fourier coefficients of \(f*f\) are the nonnegative coefficients of \(f^\circ*f\), the triangle inequality applies after multiplication, and \(\widehat\nu\ge0\). Thus \(g=\beta(f^\circ*f)\) has \(L^{p_0}(\nu)\) norm at least \(1/8\), and every integer moment against \(\nu\) is nonnegative for the same Fourier reason. Hence
\[
 \mathbb E_\nu(1+g)^{16p_0}\ge {16p_0\choose p_0}8^{-p_0}\ge2^{p_0}.
\]
Define \(F=\beta(\mu_{A'}^\circ*\mu_{A'})\). On the support of \(\nu\), \(1+g-F\in[(1-u)^2,1-u]\). Thus
\[
 \|F(x-y)\|_{16p_0,U\times U}\ge2^{1/16}-10^{-6}>1+1/32,\qquad 0\le F\le 1/a\le e^M. \tag{3}
\]
In particular \(F\) is a real Gram kernel. The vectors \(v_x(t)=\sqrt\beta\,\mu_{A'}(t+x)\) with Haar inner product satisfy \(\langle v_x,v_y\rangle=F(x-y)\). Translating every index is an orthogonal transformation.

## 3. A common sift with an inverse moment

For a nonempty \(X\subseteq U\) and integer \(q\ge1\) let \(T=\|F(x-y)\|_{q,X\times X}>0\). Intersect \(X\) with \(q\) independent uniform ambient translates of \(A'\), getting \(E\) of survival fraction \(s\). The chance for a fixed pair to survive one translate is \(a^2\beta F(x-y)\). Thus \(\mathbb E s^2=(a^2\beta T)^q\) and \(\mathbb E s=(a\beta)^q\). Tilt the experiment by \(s^2/\mathbb E s^2\). It then has
\[
 \mathbb E_{\rm tilt}(1/s)=\frac{\mathbb E s}{\mathbb E s^2}=(aT)^{-q},\qquad
 \mathbb E_{\rm tilt}\mathbb E_{x,y\in E}(T/F(x-y))^q=\Pr_{X^2}(F>0)\le1 .
\]
The tilt assigns zero mass to \(s=0\). For the second identity cancel the survival probability for each positive pair. Zero pairs cannot survive. By Markov there is a common \(E\) with
\[
 |E|/|X|\ge(aT)^q/4,\qquad \mathbb E_{E^2}(T/F)^q\le4. \tag{4}
\]
In particular \(\mathbb E_{E^2}F\ge4^{-1/q}T\) by Jensen.

First sift \(U\) using \(q_0=16p_0+10000\). By (3) and moment monotonicity on \(U^2\), the \(q_0\)-norm is at least \(1+1/32\). Applying (4) and Jensen gives a mean of \(F(x-y)\) on \(E_0^2\) of at least \(1+2^{-7}\). Thus \(\sigma_1\ge\mathbb E_{E_0^2}F(x-y)\ge1+2^{-7}\) for the first order below. Fix \(\epsilon=2^{-44}\). For \(j=1,2,\ldots\) let
\[
 q_j=\text{smallest even integer at least }\max(2^{50},M/(j\ln(2M))).
\]
No comparison of \(q_0\) with \(q_1\) is needed. Put \(\sigma_j=\|F\|_{q_j,E_{j-1}^2}\), where the argument of \(F\) is always the difference. Sift \(E_{j-1}\) by (4) at that order to obtain \(E_j\). Stop as soon as \(\sigma_{j+1}\le(1+\epsilon)\sigma_j\), testing the **next** order on \(E_j\). Prior failures give
\[
 (1+2^{-7})(1+\epsilon)^{j-1}\le\sigma_j\le1/a .
\]
Thus \(j=O(M)\), \(\sum_{i=0}^j q_i=O(M)\) by harmonic summation, and the final \(E=E_j\) satisfies \(h=\ln(|U|/|E|)=O(M^2)\) by (4). The constants are absolute and very large. This entire search stays in \(U\) without changing the main set.

Write \(\sigma=\sigma_j,\ Q=q_{j+1}\) and let \(p\) be the largest even integer at most \(\epsilon Q\). Then \(p\ge64,\ p\ge\epsilon Q/2,\ Q\le q_j\). On \(E^2\), for \(Z=F/\sigma\),
\[
 \|Z\|_Q\le1+\epsilon,\qquad \mathbb E Z^{-q_j}\le4,\qquad
 \|Z-1\|_p\le 5\epsilon . \tag{5}
\]
Indeed for \(t>0,\ r\ge1\), \((t-1)_+\le t^r/r\) and \((1-t)_+\le t^{-r}/r\), by convexity. Use the former on \(Z/(1+\epsilon)\) with \(r=Q/p\), adding \(\epsilon\), and the latter on \(Z\) with \(r=q_j/p\). Their bounds are \(\epsilon+(1+\epsilon)p/Q\) and \(4^{1/p}p/q_j\).

## 4. Concentration about all translated means

Let \(H(w)=\mathbb E_{x,y\in E}F(x-y+w)\). We claim for every fixed \(w\) that
\[
 \|F(x-y+w)-H(w)\|_{p,E^2}\le 2^{-15}\sigma . \tag{6}
\]
The probability space in (6) is two fresh independent uniform points of \(E\) for each \(w\). No common exceptional set over \(w\) is required.

For independent \(x,x',y,y'\) in \(E\) let \(D=v_x-v_{x'}\), \(D'=v_y-v_{y'}\). By expanding \(\langle D,D'\rangle\), the four copies of \(\sigma\) cancel with signs \(+,-,-,+\) and (5) gives \(\|\langle D,D'\rangle\|_p\le20\epsilon\sigma\). In a real tensor power, evenness and Cauchy–Schwarz give
\[
 \begin{aligned}
 \mathbb E|\langle D,v_{y-w}\rangle|^p
 &=\left\langle \mathbb E D^{\otimes p},\mathbb E v_{y-w}^{\otimes p}\right\rangle\\
 &\le\big(\mathbb E\langle D,D'\rangle^p\big)^{1/2}
       \big(\mathbb E F(y-y')^p\big)^{1/2}.
 \end{aligned}
\]
The [Lean check](../lean/Cycle5Tensor.lean) proves the squared one-sided moment bound under the Gram identities for every natural power. Evenness identifies absolute moments here. Minkowski, the successive replacements and Jensen are used on paper. The squared norms on the right use separate independent copies. The common shift cancels from the second. Thus replacing \(x\) by a fresh copy has difference norm at most \(\sqrt{20\epsilon(1+\epsilon)}\,\sigma\). Interchanging the roles of \(x\) and y gives the same bound for replacing y. Replace both successively, and average the fresh pair by Jensen. Twice this bound is below \(2^{-15}\sigma\), proving (6).

## 5. A sample small enough for the gain

Put \(P=\{z:F(z)\ge(1-2^{-12})\sigma\}\), \(f_1(x)=\mathbb E_{y\in E}1_P(x-y)\), \(J(w)=\mathbb E_{x\in E}f_1(x+w)\). By (5) and Markov, \(J(0)\ge1-2^{-12}\). If \(H(w)\le(1-2^{-10})\sigma\), (6) and Markov give
\[
 J(w)\le (2^{-15}/(2^{-10}-2^{-12}))^p < e^{-p}. \tag{7}
\]
This is where the Gram property is essential.

Let \(S\) be a regular dilation of \(U\) with relative scale between \(1/(4000(d+1))\) and \(1/(2000(d+1))\). Then \(E+S-S\) and \(E+S\) are in \(W=U_{1+1/(400d)}\), of size at most \(2|U|\). Take
\[
 l=\left\lceil 16p^{-1}\ln(128|W|/|E|)\right\rceil .
\]
For a tuple y of \(l\) independent draws from \(E\) let \(f_y\) be the empirical version of \(f_1\). For each \(x\) with \(f_1(x)<e^{-p/2}\), the probability \(f_y(x)\ge1/2\) is at most \(2^l e^{-pl/4}\le e^{-pl/8}\). Hence the expected number of such false positives in \(W\) is at most \(|E|/128\). Also the expected fraction of \(E\) where \(f_y<1/2\) is at most \(2(1-J(0))\). By Markov at least half the tuples have at most \(|E|/16\) false positives in \(W\) and at most \(|E|/16\) low empirical points in \(E\).

Count pairs of a good tuple y and \(t\in S\) by their common translate \(z=y+(t,\ldots,t)\in(E+S)^l\). Some \(z\) has a set \(Y\subset S\) of admissible \(t\) with
\[
 h_Y=\ln(|S|/|Y|)\le\ln2+l\ln(|E+S|/|E|)
 \ll 1+h+(1+h)^2/p. \tag{8}
\]
For \(t,t'\in Y\), \(f_{z-t}(x)=f_{z-t'}(x+t-t')\). At least \(7|E|/8\) points \(x\) of \(E\) therefore have \(f_1(x+t-t')\ge e^{-p/2}\). In particular \(J(t-t')>e^{-p}\). By (7),
\[
 H(t-t')>(1-2^{-10})\sigma\qquad(t,t'\in Y). \tag{9}
\]
The sample length \(l\) is of order at most \(1+(h+1)/p\). Using a constant-success empirical approximation would lose the division by \(p\).

## 6. One difference suffices for the actual restriction

The Fourier coefficients of \(H\) are \(W_g x_g^2\ge0\), with \(W_g=\beta|\mathbb E_{A'}g|^2\), \(x_g=|\mathbb E_E g|\). Their sum is \(H(0)\le(1+\epsilon)\sigma\) by (5). Averaging (9) over \(Y^2\) multiplies them by \(|\mathbb E_Yg|^2\). Outside \(\Omega=\{g:|\mathbb E_Yg|\ge1/2\}\) this loses at least three quarters of the mass there. Hence
\[
 \sum_{\Omega} W_g\ge\sum_\Omega W_g x_g^2
 \ge [1-2^{-10}-(4/3)(\epsilon+2^{-10})]\sigma
 \ge (1-2^{-8})\sigma. \tag{10}
\]
The conservative subtraction also works when \(H(0)<\sigma\).

For completeness, a local phase argument gives a regular \(V\) with at most \(O(1+h_Y)\) added characters and \(|1-g(v)|\le2^{-14}\) for \(g\in\Omega,v\in V\). Take \(m=\lceil64(h_Y+2)\rceil\), \(R\) regular inside \(S\) at relative width between \(1/(800m(d+1))\) and \(1/(400m(d+1))\), and \(\Gamma=\{g:|\mathbb E_Rg|\ge1/2\}\). Let $Z$ be the density of the law of a uniform point of \(S_{1+1/(400(d+1))}\) plus \(m\) independent uniform \(R\) points. The density \(\mu_Y\) is pointwise bounded by \(2e^{h_Y} Z\) by containment and regularity. Off \(\Gamma\) the character expectations satisfy \(|\mathbb E_Z g|\le 2^{-m}\), where \(\mathbb E_Z g=\mathbb E_y Z(y)g(y)\).

Greedily choose each new \(g\in\Omega\) outside \(\Gamma\) plus all sums of the previous choices with coefficients \(0,\pm1\). Every nonempty such signed sum avoids \(\Gamma\), by solving for its last term and using symmetry. If \(m\) choices were possible, rotate each by a unit constant so its Y-mean is real at least \(1/2\). The product of \(1+\frac14\Re(g_{\rm rotated})\) has Y-mean at least \(e^{m/16}\) by \(\ln(1+x)\ge x-x^2\) for \(|x|\le1/2\) and Jensen. Its Z-mean is at most \(1+2^{-m}(1+1/4)^m\le2\) by expansion. This contradicts the domination since \(e^{m/16}>4e^{h_Y}\).

Take \(c_0=2^{-24}\) and \(R'=R_{c_0/(d+1)}\). For \(v\in R'\), regularity gives \(|(R+v)\triangle R|\le200c_0|R|\). Dividing the character sum comparison by \(|R|/2\) gives \(|1-g(v)|\le400c_0<2^{-15}\) for \(g\in\Gamma\). Adjoin the chosen generators at the inherited radius
\[
 r_0=\operatorname{rad}(R')\le\frac{2^{-24}r_S}{400m(d+1)^2}<\frac{2^{-15}}m,\qquad r_S=\operatorname{rad}(S)\le1.
\]
Regularize within a factor two. Each signed representation costs at most \(2^{-15}+m(2^{-15}/m)=2^{-14}\). The radius ratio from \(S\) to \(V\) is \(O(m(d+1)^2)\). The four earlier dilations cost at most \((2/\lambda)^3\,4000(d+1)\) in radius ratio since the image under doubling preserves radius. Thus the full log loss is \(O(\ln(2+(d+1)M))\).

By Parseval and the mean one of the nonnegative convolution,
\[
 \beta\|\mu_{A'}*\mu_V\|_\infty\ge
 \beta\|\mu_{A'}*\mu_V\|_2^2\ge(1-2^{-14})^2(1-2^{-8})\sigma .
\]
By symmetry, \((\mu_{A'}*\mu_V)(t)=|A'\cap(t+V)|/(a\beta |V|)\). At a maximizing translate this gives net relative-density factor at least
\[
 (1-2^{-11})(1-2^{-14})^2(1-2^{-8})(1+2^{-7})(1+\epsilon)^{j-1}
 > (1+2^{-12})(1+\epsilon)^{j-1}. \tag{11}
\]
Retain the actual restricted points of \(A'\) there. The net log gain is at least \(c_1 j\) for an absolute \(c_1>0\). This uses the gain before preparation as the comparison baseline.

## 7. Global count

By (8), \(h=O(M^2)\), and \(p\gg M/((j+1)\ln(2M))\), the added rank is \(O(M^3 j\ln(2M))\). The sum of \(j\) over such steps is \(O(M)\) by (11) and telescoping log density. The direct preparation moves add no rank and there are \(O(M)\) steps altogether. The final rank is \(O(M^4\ln(2M))\), and total log reciprocal radius through the terminal dilations is \(O(M\ln(2M))\). Density cannot exceed one, so the iteration must terminate by (2). The Bohr volume bound then gives
\[
 \ln n\le\ln(2/(a\gamma))+d\ln(8/\operatorname{rad}(B_2^*))
 \ll M^5\ln^2(2M).
\]
For integers embed \([1,N]\) into the group of order \(2N+1\). A congruence between an endpoint sum and twice a midpoint is equality in the integers because the difference has modulus at most \(2N-2\). For a maximum free set \(M=\ln(N/r_3(N))+O(1)\), and \(M=O(\ln N)\). For large \(N\), if \(M>\ln N\) then \(r_3(N)<(4N+2)/N<5\) and (1) follows immediately. Otherwise \(\ln(2M)\ll\ln\ln N\). The group estimate forces \(M\to\infty\) as \(N\to\infty\). Substitution gives (1).

The result improves the exponent in this project'\(s\) upper argument. The power gap to the square-root scale of the construction and the relative-error question remain open. The argument makes no assertion about fixed lengths greater than three.
