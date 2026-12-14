# Claim register

[Paper](paper/Erdos142-Unified.pdf) · [Study index](docs/STUDY_INDEX.md) · [Verification](VERIFICATION.md)

Each entry names a statement, the relevant hypothesis and the strongest available evidence. The labels refer to the unified manuscript. The full asymptotic arguments are unrefereed.

| ID | Statement and assumptions | Proof or evidence |
|---|---|---|
| A | In an odd-order finite abelian group of size $n$, a nonempty 3-free set of density $\alpha$ gives $\ln n\ll M^5\ln^2(2M)$ with $M=\max(2,\ln(2/\alpha))$. Embedding the interval yields the proposed fifth-root estimate. | [§§1–7](paper/source/upper.tex), paper proof |
| A.1 | The tilted reciprocal identity excludes empty outcomes from the tilted support. | [Exact examples](checks/cycle5_fifth_check.py) and §3 |
| A.2 | One-sided weighted moment inequality under the Gram identities for every natural power. | [Lean declaration](lean/Cycle5Tensor.lean), [axioms](evidence/lean-recheck.txt) |
| A.3 | Even powers, successive replacements and Jensen give translated concentration. Rare sampling and the rank sum complete the iteration. | [Proof](paper/cycle5_reviewed_upper.pdf), [audit](audits/audit5_tensor_sampling.md) |
| B | The modified two-state recursion gives the leading rate and secondary term stated on the homepage. | [§§9–10](paper/source/geometry.tex), [arithmetic](checks/cycle5_retrim.py), computer-assisted |
| C | For odd $q\ge3$, maximizing over digit alphabets, label maps and admissible unions of complete classes gives density $(\lceil q/2\rceil/q)^d\exp(o(d))$ for $r^3 2^r=o(d)$. See Theorem C for the doubling condition. | [§§11–12](paper/source/carries.tex), [integer check](checks/cycle5_integer_carry.py) |
| D | For $k=7,8$ the two-interval maximum is $31/48$ under §13's list condition. The integer bounds use an additional counting argument. | [§13](paper/source/lengths.tex), [enumeration](checks/cycle5_seven.py) |
| E | One fixed $3\le j\le32$ has $r_{j+1}(N)-r_j(N)\to\infty$ and a ratio gap on arbitrarily large power windows. | [§14](paper/source/lengths.tex), depends on A and O’Bryant |
| F–G | Full occupancy gives the sharp product estimate. The six-label cases have separate rational certificates. | [§15](paper/source/boxes.tex), [correction](audits/cycle5_general_review.md) |

An exact computation proves its specified finite assertion. A counterexample to a proposed intermediate step rules out that step alone.
