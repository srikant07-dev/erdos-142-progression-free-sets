# Approaching a quarter power

**Experimental working note, 14 December 2026.** This proposed argument is separate from the [unified manuscript](../paper/Erdos142-Unified.pdf). It has no external review or complete formal proof.

[Read the note](adaptive.pdf) · [Source](adaptive.tex) · [Arithmetic checks](check_bounds.py) · [Lean lemmas](QuarterReview.lean)

For sufficiently large $N$, put $X=\ln N$. The proposed estimate is

$$
r_3(N)\le N\exp\{-X^{1/4}\exp[-C(\ln X)^{2/3}(\ln\ln X)^{1/3}]\}.
$$

For fixed $C>0$, the saving in the exponent eventually exceeds $X^s$ for each fixed $s<1/4$, while its ratio to $X^{1/4}$ tends to zero. The exact quarter-power estimate and the asymptotic equivalent in Erdős #142 remain outside the claim.

The argument combines [Roth Subquarter](https://github.com/c0ldzy17/roth-subquarter/tree/cc026e0360d8784eb2946418d7cdb51074fe3eab) and [Lewis](https://github.com/ZachL111/repeated-smoothing/tree/29afc11f829779b9bca3a8c6802ca752a184997c) with the local arithmetic step. See [method credits](../THIRD-PARTY.md). In the pinned Roth Subquarter source, the stronger target named ManuscriptBound in R3/Statements.lean is a definition. A deduction assuming that target does not establish it.

Run the full and Lean suites in the [reproduction guide](../REPLICATION.md). They check selected inequalities and finite instances. The analytic inputs, uniformity of the estimates as the orders vary, and assembly of the iteration still require mathematical review.
