# Fifth-root upper bound

[All studies](../../docs/STUDY_INDEX.md) · [Paper, §§1–7](../../paper/Erdos142-Unified.pdf) · [Reproduction](../../REPLICATION.md)

## How can sampling use fewer translates?

A high autocorrelation moment and a tilted random intersection give upper and inverse moments on one square. Tensor Cauchy–Schwarz then controls deviations from each translated mean. The probability of crossing the threshold at a low mean falls exponentially in the moment order. This saves a factor in the sample length.

## Scope and review

Check the passage from (6) to (9) and the cumulative rank bound. Lean covers the one-sided algebraic inequality. The analytic iteration is a paper argument.

## Proof and evidence

- [fifth_root.pdf](../../paper/fifth_root.pdf)
- [Cycle5Tensor.lean](../../lean/Cycle5Tensor.lean)
- [cycle5_fifth_check.py](../../checks/cycle5_fifth_check.py)
- [audit5_fifth_root_resolution.md](../../audits/audit5_fifth_root_resolution.md)
- [lean-recheck.txt](../../evidence/lean-recheck.txt)
