# A fixed adjacent pair among lengths 3 through 33

13 December 2026. Corollary of the [fifth-root argument](cycle5_fifth_root.md) and [O'Bryant, Corollary 1](https://arxiv.org/pdf/0811.3057#page=2). This updates [the earlier calculation](../audits/frontier_review.md) and the range considered in the general draft (earlier working note). We use the ideas in the dossier's [interval argument](https://github.com/0thernes/erdos-142-frontier-dossier/blob/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/adjacent_windows/README.md) and [gluing lemma](https://github.com/0thernes/erdos-142-frontier-dossier/blob/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/adjacent_persistence/Gaps.tex).

Write \(G_k(n)=\ln(n/r_k(n))\) and \(\Phi(n)=(\ln n/(\ln\ln n)^2)^{1/5}\) for large n. Then there are one fixed \(3\le j\le32\) and \(c>0\) with the following properties.

* For each fixed real \(H\ge2\) there are arbitrarily large Y such that \(r_j(n)/r_{j+1}(n)\le e^{-c\Phi(n)}\) for **every integer** \(Y^{1/H}\le n\le Y\).
* Throughout these intervals every maximum \((j+1)\)-free set contains at least
\[
 \frac{(j-1)^{j-1}}{j^j}e^{(j-1)c\Phi(n)}r_{j+1}(n)
\]
distinct nonconstant increasing j-term progressions.
* For this same j, \(r_{j+1}(N)-r_j(N)\to\infty\) over all integers N.

Indeed \(G_3\gg\Phi\), whereas \(G_{33}=O((\ln n)^{1/6})=o(\Phi)\), since \(2^5<33\le2^6\). Choose the first \(j+1\) with \(\liminf G_{j+1}/\Phi=0\). Then \(G_j\ge 2c\Phi\) eventually for some fixed \(c>0\). For the given H choose arbitrarily large Y with \(G_{j+1}(Y)+\ln2\le cH^{-1/5}\Phi(Y)\). Partitioning a set on Y into blocks of length at most n gives \(r_{j+1}(Y)\le\lceil Y/n\rceil r_{j+1}(n)\), so \(G_{j+1}(n)\le G_{j+1}(Y)+\ln2\). In the stated interval \(\Phi(n)\ge H^{-1/5}\Phi(Y)\), which proves the first claim.

Put \(s=r_{j+1}(n), b=r_j(n)\). Independently keep each point of a maximum set with probability \(p=jb/((j-1)s)\le1\) for large Y. Remove one point of each surviving progression of length j, skipping those already destroyed. If the original count is T, expectation gives \(b\ge ps-p^jT\). Rearranging proves the second claim.

For \(N\ge2Y-1\) take an optimal j-free prefix of length \(N-2Y+1\), leave \(Y-1\) sites empty and append an optimal \((j+1)\)-free suffix of length Y. A crossing progression would have step at least Y, hence only one suffix term and j prefix terms. This is impossible. Subadditivity of \(r_j\), with \(r_j(0)=0\), now gives
\[
 r_{j+1}(N)-r_j(N)\ge r_{j+1}(Y)-2r_j(Y).
\]
The right side is arbitrarily large along the good Y since \(r_{j+1}(Y)\ge Y\exp(-c\Phi(Y))\) there. Choosing one Y for each desired lower threshold proves the limit.

This identifies neither the index nor the limiting ratio over all N. The previous argument using the sixth root gave \(3\le j\le64\).
