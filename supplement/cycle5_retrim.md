# A smaller secondary cost at the same rate

13 December 2026. Working refinement of [the terminal argument](cycle5_terminal.md). We used the suggestion in the other tower draft, §2.2 (earlier working note) to test a wider trim. This conclusion uses neither that draft's untrimmed estimate nor its obstruction claim.

With \(L=\ln N,\lambda=0.58050965928,A_*=-\ln\lambda\), the resulting bound is
\[
 \ln(N/r_3(N))\le\sqrt{8A_*L}+6.135\,L^{1/4}+O(\ln L).
\]

1. Keep the same W and displacement of [cycle 4](cycle4_geometry.md). Set \(\epsilon=4.9\cdot10^{-13}\), \(\theta=\epsilon^2/5\). The previous rounded statement of residual \(>1.5\cdot10^{-12}\) alone is insufficient. Recompute all 2048 cells from the lower enclosure of \(P^4H\). Using \(\sup W\le1.00025\), the smallest lower bound for \(\lambda^{-4}P^4H-(\lambda-\rho)G-4\epsilon\sup W\) is greater than \(1.5\cdot10^{-14}\). Hence \(P_\epsilon W\ge\lambda W\). The loss of \(4\epsilon\) in angular length applies also when an interval disappears.
2. The terminal interval and root are unchanged. The exact root check gives \(W(.30,0)\ge9999999274011/10^{13}\). The 514 band bounds still give \(w(s)\ge.4906 W(s,t)\) since these data do not depend on the trim. Thus \(.4906 W(.30,0)/\lambda>.8451\), and block volume is at least \(.8451\lambda^d\).
3. With the new trim the Lipschitz proof is unchanged. The checker reevaluates the earlier-row credit, mixed crossing, later loss and weighted distance inequalities with the new \(\theta\). Therefore the summed height argument in [the transfer, §3](frontier_tower_transfer.md) applies with \(\beta=-\ln(.8451)\) and \(T=-\ln\theta=\ln5+26\ln10-2\ln4.9\). Balancing block count again gives coefficient \(\sqrt{2\beta T}(2/A_*)^{1/4}<6.135\). To bound T from above the subtracted logarithm uses its lower enclosure.

[Exact checker](../checks/cycle5_retrim.py) · recorded output (earlier working note). The mathematical dependencies of the previous transfer remain. This changes the secondary coefficient only. No finite threshold or external verification of this refinement is claimed.
