# A bounded potential on both full height charts

12 December 2026. Internally proved and independently checked. This note uses the two charts of [cycle 1, Section 2](cycle1_lower.md). It changes the geometric induction. In particular there is no seam deletion at any step of that induction.

## Result

Use any fixed slope \(c\in[1.59,1.60]\) and the exact untrimmed operator
\[
 K_c g(x)=\int_{-x/4}^{x/2}g(\min(1,2/3+ct))\,dt,\qquad J=[1/4,1].
\]
Write \(\rho_c\) for its exponential growth rate. For every such slope and all sufficiently large integers \(N\), with \(L=\log N\),
\[
 \log(N/r_3(N))\le \sqrt{-8\log\rho_c}\sqrt L+O(L^{1/4}).
\]
Also for odd \(m\ge3\), uniformly as \(D\to\infty\),
\[
 r_3((\mathbb Z/m\mathbb Z)^D)\ge m^{D-2}\rho_c^D\exp(-O(\sqrt D)).
\]
In particular take the maximizing stationary slope from the [switching theorem](cycle2_lower.md) to use its exact rate. This is a statement about a construction, with no upper bound on the size of arbitrary free sets. The switching theorem is needed only to identify the best slope in that family.

The new property is finite-depth control even with the entire open intervals of heights. Potential values stay below one. A point gets a smaller coefficient in the midpoint inequality if its history passes very near the seam. One final selection controls the product of the distances to all seams. The proof applies to much more general choices of scores as specified below.

## 1. Full support and invariant

Use Haar probability on a torus, nearest representatives for norms, and a score \(x\in[0,1]\) with sum at most two whenever three selected points add to a specified target. Start with \(0<z<1/2\), target zero and \(x=1-z\). For a new coordinate \(v\) and old physical coordinates \(z\), take precisely the two open intervals
\[
 1/2-x(z)/2<v<1/2,\quad I=z,\qquad
 1/2<v<1/2+x(t-2z)/4,\quad I=t-2z,
\]
requiring the inherited point \(I\) in the old set in the respective case. The new target is \((t,1/2)\). For stationary growth give the point score \(\min(1,2/3+c(1/2-v))\). Target heights summing to \(1/2\) would be three lows, forcing old score sum strictly greater than two. The only other possible real sum is \(3/2\), when the raw scores sum to two. The seed has the required cap since its target triples sum to one in real coordinates. The slope range ensures scores remain in J. The defect and deletion arguments below also work with any measurable score choices in \([0,1]\) satisfying the successive caps.

Set \(\Phi_0(z)=z\), \(\Phi'(z,v)=(2\Phi(z),v)\), \(f_0(z)=z^2\), \(b_0=1/4\), and
\[
 f'(z,v)=v^2+\lambda(v-1/2)^2f(I),\qquad
 b'(z,v)=b(I)(v-1/2)^2/4096,\qquad \lambda=1/256 .
\]
Primes indicate a lift. Then \(0\le f\le1\) by \(v<3/4\), and \(0<b\le4096^{-j}/4\) after j lifts. For every selected triple \(p+q=2w\), with either endpoint called p, we claim
\[
 f(p)+f(q)-2f(w)\ \ge\
 (f(p)-f(q))^2/64+b(p)\|\Phi(p-q)\|^2.                    \tag{1}
\]
At the seed the midpoint is real, the left side is \((p-q)^2/2\) and \(|p^2-q^2|\le|p-q|\).

## 2. Proof of the induction

Suppose the inherited dimension is \(n=j+1\). Write \(u_i=v_i-1/2,\ d=v_p-v_q,\ s=(u_p+u_q)/2,\ \Delta=v_p+v_q-2v_w\). The integer \(\Delta\) is in \(\{-1,0,1\}\). At \(-1\), both endpoints are low and the middle high. Their inherited points sum to the old target by the torus midpoint equation, but the old scores sum to more than \(2-2(v_p+v_q)+4(v_w-1/2)=2\). Thus this wrap is impossible. In all cases \(b(I_p)(n+1)\le1\) by the geometric bound above.

At \(+1\), the square term contributes \(d^2/2+(v_p+v_q+2v_w)/2\ge1/2\). The inherited terms cost at most \(\lambda/2\). The whole right side is at most \(1/64+1/(4\cdot4096)\) by the dimension bound.

At zero wrap with opposite charts, \(|u_i|\le |d|\) at all three points. The left side is at least \((1/2-2\lambda)d^2\) and \(|f'_p-f'_q|\le1.5|d|+\lambda d^2\le2|d|\). The weighted distance costs at most \(d^2/(4\cdot4096)\). This pays (1) even arbitrarily close to the seam.

At zero wrap in the same chart, the middle shares that chart, \(u_w=s\), and the inherited points form a midpoint. Abbreviate \(f_i=f(I_i),\ a=f_p-f_q,\ H=b(I_p)\|\Phi(I_p-I_q)\|^2\). Expansion gives
\[
 \Delta f'=d^2/2+\lambda[s^2(f_p+f_q-2f_w)+sd a+d^2(f_p+f_q)/4]
 \ge d^2/4+\lambda(1/64-\lambda)s^2a^2+\lambda s^2 H .
\]
Here \(\Delta f'\) denotes the midpoint defect, and the mixed term is paid by \((d/2+\lambda s a)^2\ge0\). Also
\[
 |f'_p-f'_q|\le2|d|+\lambda |s||a|/2.
\]
Indeed expand the perturbation as \(s^2 a+sd(f_p+f_q)+d^2 a/4\), use \(|s|\le1/2, |d|\le1\), and bound the last term by \(|d|/4\). Its resulting squared bound divided by 64 is at most \(d^2/8+\lambda^2 s^2a^2/128\). The height distance costs at most \(d^2/4096\). Since \(|u_p|\le2|s|\) and the physical old covered squared distance is at most four times the inherited covered one, the old cost is at most \(16s^2H/4096=\lambda s^2 H\). For the high chart the two old distances are actually equal by reflection and doubling. This proves (1).

## 3. Final selection and transfer

For each point after j lifts let \(P_j\) be the product of \(|v-1/2|\) along its actual inherited history, with \(P_0=1\). On the full selected set \(A_j\),
\[
 \int_{A_j} P_j^{-1/2}\le 3^j/2 .
\]
Indeed the low and high substitutions both preserve Haar measure, and the two one-dimensional integrals together are bounded by \(2\sqrt{1/2}+2\sqrt{1/4}<3\). Iteration starts from seed measure \(1/2\). Thus discarding points with \(P_j<2^{-12j}\) loses at most \((3/64)^j/2\) in absolute measure. Every remaining point satisfies \(b\ge 2^{-36j-2}\). There is no conditioning of the transfer operator between lifts.

For the stationary family the full volume is \(\int_0^{1/2} K_c^j1(1-z)\,dz\), by the two substitutions. To see a uniform lower bound, let \(a_j=\sup_J K_c^j1\). It occurs at one by nesting. Submultiplicativity gives \(\rho_c=\inf_{j\ge1}a_j^{1/j}=\lim a_j^{1/j}\), by dividing into blocks of any fixed length. Also \(\rho_c\ge3/16\) from the minimum row sum. For every \(x\ge1/2\) the next score interval contains the entire integration segment \(0\le t\le1/4\). Within it \(t\ge 1/(3c)\) gives score one. Hence \(K_c^j1(x)\ge (1/4-1/(3c))a_{j-1}\) for \(j\ge1\). This gives volume \(\gg\rho_c^j\) with an absolute implied constant even after deletion for large j. The argument also proves a general transfer rule. Any family of such scored lifts of full volume \(\gg R^j\) for fixed \(R>3/64\) retains that order after deletion.

Use \(j=\lfloor\sqrt D\rfloor\) and independent blocks of length \(j+1\), filling the remaining at most j coordinates with seeds. Sum the potentials after multiplication by \(2^{36j+2}\). Inequality (1) then dominates the full covered squared distance, and log range is \(O(\sqrt D)\). The total log volume is at least \(D\log\rho_c-O(\sqrt D)\). The band, ellipsoid avoidance and translation argument of [cycle 1, Section 3](cycle1_lower.md) applies directly. In particular use band width \(DN^{-2/D}/(16\pi e)\), dimension nearest \(\sqrt{2L/(-\log\rho_c)}\), or width \(1/(4m^2)\) on a translated odd grid. This proves both bounds.

The exact finite checks (earlier working note) and [Lean algebra](../lean/Cycle2Geometry.lean) cover parts of the proof. The asymptotics and the cap and measure arguments above are analytic.
