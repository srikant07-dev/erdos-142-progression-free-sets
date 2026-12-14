# Verification boundaries

[Reproduction instructions](REPLICATION.md) · [Claim register](RESULTS.md)

| Layer | Evidence | What remains to check |
|---|---|---|
| Finite tensor algebra | [Cycle5Tensor](lean/Cycle5Tensor.lean) | Even-power identification, Minkowski, replacements, Jensen and the analytic iteration |
| Auxiliary inequalities | [Height](lean/Cycle1Height.lean), [geometry](lean/Cycle2Geometry.lean), [carry](lean/FrontierCarry.lean) | Applicability and assembly of the arguments |
| Arithmetic | [Python log](evidence/full.txt), [tower log](evidence/tower.txt) | Validity of the reductions to finite checks |
| Historical replays | [Earlier logs](evidence/previous) | These describe earlier revisions. Some upstream proofs have additional hypotheses. |
| Integrity | [Checksums](SHA256SUMS) | File consistency alone establishes no mathematics |

[Lean output](evidence/lean.txt) lists the axiom dependencies. The tower suite executes the independent Python verifier. The upstream Lean certificate is a data input to that suite. The four local Lean modules are compiled separately.

The finite scripts in [checks](checks) include helper modules, historical comparisons and search workers. The [runner](verify.py) defines exactly which entry points execute.
