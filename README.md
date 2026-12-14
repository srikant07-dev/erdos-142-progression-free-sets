![Erdős 142 — Progression-free sets in intervals and finite groups](assets/banner.svg)

[**Read the paper · 34 pages**](paper/Erdos142-Unified.pdf) · [Five main claims](RESULTS.md) · [12 studies](docs/STUDY_INDEX.md) · [Reproduce the checks](REPLICATION.md) · [Credits](THIRD-PARTY.md)

**Open problem · AI-assisted manuscript · Independent mathematical review invited**

How many integers can we keep from 1 through $N$ without keeping a whole arithmetic progression of length $k$? Call that maximum $r_k(N)$. [Erdős problem 142](https://www.erdosproblems.com/142) asks for an asymptotic equivalent for every fixed $k\ge 3$. Our estimates leave a gap even for three terms.

## Three terms

### A · Upper estimate

The manuscript proposes that for some absolute $c>0$ and sufficiently large $N$,

$$
r_3(N)\le N\exp\left[-c\left(\frac{\ln N}{(\ln\ln N)^2}\right)^{1/5}\right].
$$

The fifth-root estimate improves on the exponent in [Raghavan, Theorem 1.4](https://arxiv.org/abs/2603.27045v3) if the argument holds. Two public manuscripts already give stronger estimates for every fixed $0<s<1/4$ in $r_3(N)\le N\exp(-c_s(\ln N)^s)$. See [Roth Subquarter](https://github.com/c0ldzy17/roth-subquarter/tree/cc026e0360d8784eb2946418d7cdb51074fe3eab) and [Zachary J. Lewis, Repeated smoothing](https://github.com/ZachL111/repeated-smoothing/tree/29afc11f829779b9bca3a8c6802ca752a184997c). We make no record or priority claim.

A [separate experimental note](experimental/README.md) studies how the exponent might approach $1/4$ as $N$ grows. The argument remains under review and loses a factor that tends to zero relative to the exact quarter power.

The key question is how a large autocorrelation changes under translation. Its mean can change. Controlling fluctuations about **each translated mean** allows a shorter sample in the density increment argument.

[Detailed proof](paper/fifth_root.pdf) · [Six-page proof](paper/cycle5_reviewed_upper.pdf) · [Tensor lemmas](lean/Cycle5Tensor.lean) · [Audit and corrections](audits/audit5_fifth_root_resolution.md)

### B · Lower construction

Write $D_3=\ln(N/r_3(N))$ and $L=\ln N$. For sufficiently large $N$, the proposed two-state construction gives

$$
D_3\le \sqrt{-8\ln(0.58050965928)L}+6.135L^{1/4}+O(\ln L).
$$

The displacement changes the original recursion. The numerical comparison and the transfer back to integers need separate checks. [Geometry](paper/source/geometry.tex) · [Modified comparison](checks/cycle5_retrim.py) · [Independent replay](evidence/tower.txt) · [Upstream contributions](THIRD-PARTY.md)

![Exponent gap for the logarithmic density loss](assets/bounds.svg)

## Beyond the two estimates

| Study | What the manuscript claims | Scope |
|---|---|---|
| [C · Digit layers](studies/06-cancellation-between-coordinates/README.md) | Sharp exponential rate for complete label-count classes | Odd base and a specified doubling condition |
| [D · Seven and eight terms](studies/08-seven-and-eight-terms/README.md) | Optimal support of measure 31/48 | Two intervals satisfying the list condition |
| [E · Adjacent lengths](studies/09-adjacent-progression-lengths/README.md) | One fixed index between 3 and 32 has a persistent gap | Depends on A and O'Bryant's construction. The index remains unidentified |

![Two half-open intervals of total length 31/48](assets/support.svg)

## Review the evidence

- **Read the argument** in the [research guide](docs/RESEARCH_GUIDE.md) and [paper sources](paper/README.md).
- **Check the calculations** with `python verify.py quick` from the repository root. See [all verification levels](VERIFICATION.md).
- **Challenge a step** using the [review guide](CONTRIBUTING.md) or explore the [open questions](OPEN_PROBLEMS.md).

The Lean proofs cover selected algebraic implications. The asymptotic estimates still require independent review. [AI use](AI_DISCLOSURE.md) · [Revision history](CHANGELOG.md) · [Citation](CITATION.cff) · [Reuse](RIGHTS.md)
