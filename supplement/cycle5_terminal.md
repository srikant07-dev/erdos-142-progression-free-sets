# A wider final interval and a freely chosen starting state

13 December 2026. Internally checked extension to the [clipped displacement construction](cycle4_geometry.md). Use its \(\lambda=0.58050965928\), \(\epsilon=10^{-13}\), positive function W, and \(A_*=-\ln\lambda\). With \(L=\ln N\) the improved bound is
\[
 \ln(N/r_3(N))\le\sqrt{8A_*}\sqrt L+6.302 L^{1/4}+O(\ln L).
\]
The leading coefficient remains below 2.08585491039. This improves the certified secondary coefficient of 13.57 for the same growth rate. No claim of an optimal remainder is intended.

## Terminal condition

Use the same transformed angular representative at each row as in the [quantitative transfer](frontier_tower_transfer.md). At the last row in state \((s,t)\) take an **open** interval centered at \(1/3\) of length
\[
 w(s)=\min(1/2,1/3+0.731s).
\]
This length is positive even at \(s=-3/8\). Every terminal interval lies in \((1/12,7/12)\). A modular midpoint with all three representatives there is an ordinary real midpoint, since the second difference lies strictly between −1 and 1. Also, for three states with sum zero, the three widths sum to at most one. The sum of the three representatives is then strictly between \(1/2\) and \(3/2\), excluding the target. This establishes both required terminal properties. The target exclusion at earlier rows follows by the same recursion as before.

Start every block at \(q_*=(3/10,0)\). The midpoint argument needs the three initial states to obey the midpoint identity, which holds for any common state. At a negative carry with low endpoints and high middle the state combination \(M(q_X+q_Z-2q_Y)\) vanishes. Only **then** do we use the three-state zero-sum exclusion. There is no need for the starting state itself to vanish.

The [exact computation](../checks/cycle5_terminal.py) checks \(w(s)\ge .4906 W(s,t)\) on every band, using the minimum width at the left endpoint and the maximum original band value plus .00025 for the four correction terms. At the root the original lower band bound alone gives \(W(q_*)>.9999\). Thus the trimmed volume at depth d is at least
\[
 (P_\epsilon^{d-1}w)(q_*)\ge .4906\,\lambda^{d-1}W(q_*)>.845\,\lambda^d .
\]
Here only the d−1 preceding rows are trimmed. The checker includes a negative control for .4907 with this particular band test.

## Weight decay

In fact the offset \(p'\) of the clipped displacement is 1-Lipschitz for the sup norm. The old first pieces have slopes 0 and 1. The sum of absolute partial derivatives of the ramp is at most one at each corner, hence throughout by separate affinity and convexity of absolute value. The remaining affine piece and both clipping candidates also have derivative sum at most one. Pointwise maxima and minima preserve the bound, and the pieces agree at the joining boundary.

Take \(\theta=\epsilon^2/5\), row weights \(w_i=\theta^i\), and the same height as in the transfer. Use squared-distance weights \(\theta w_i\) with the same endpoint-selected diagonal map. In ordinary common rows half the available defect pays their distances since \(\theta<1/4\). At the first exception i with state separation Q, the other half of the earlier defect, divided by \(w_i\), is at least \(Q^2/(36.4\theta)\) since \(9/(1-16\theta)<9.1\).

* In a negative carry that is not already excluded, \(4\epsilon\le2p'_Y-p'_X-p'_Z\le Q\), using the state midpoint. Thus the reserved earlier contribution exceeds \(2/(1-\theta)+.09\epsilon^2\), paying for the current and later rows.
* For a mixed ordinary midpoint, \(|\delta_i|+Q\ge2\epsilon\). Either \(Q\ge\epsilon\) or the current ordinary defect is at least \(\epsilon^2/2\). In both cases subtracting the later cost \(2\theta/(1-\theta)\) leaves more than \(.09\epsilon^2\).
* Positive carries already give at least \(1/2\) at that row before the later cost.

The unpaid distance terms cost at most \(\theta/(4(1-\theta))<.09\epsilon^2\) in the same units. This proves the weighted inequality, including trajectories that disagree throughout the suffix.

Finally use the balanced blocks and weighted-ball union bound of [the transfer, §3](frontier_tower_transfer.md). With \(\beta=-\ln(.845)\) and \(T=-\ln\theta=\ln5+26\ln10\), the optimized fourth-root cost is
\(\sqrt{2\beta T}(2/A_*)^{1/4}<6.302\)
by rational logarithm enclosures. Use the exact leading rate when comparing secondary terms.

Run the original table replay and the cycle 4 geometry check first, then run the terminal checker from erdos142 with Python assertions enabled. This proof depends on that particular witness, its normalization and its pointwise correction bound. The terminal argument also works with different witnesses if those bounds are recertified.
