# Verification boundaries

[Reproduction instructions](REPLICATION.md) · [Claim register](RESULTS.md)

| Layer | Evidence | What remains to check |
|---|---|---|
| Finite tensor algebra | [Cycle5Tensor](lean/Cycle5Tensor.lean) | Even-power identification, Minkowski, replacements, Jensen and the analytic iteration |
| Auxiliary inequalities | [Height](lean/Cycle1Height.lean), [geometry](lean/Cycle2Geometry.lean), [carry](lean/FrontierCarry.lean) | Applicability and assembly of the arguments |
| Arithmetic | [Python log](evidence/full.txt), [tower log](evidence/tower.txt) | Validity of the reductions to finite checks |
| Historical replays | [Earlier logs](evidence/previous) | These describe earlier revisions. Some upstream proofs have additional hypotheses. |
| Integrity | [Checksums](SHA256SUMS) | File consistency alone establishes no mathematics |

[Lean output](evidence/lean.txt) lists the axiom dependencies. The tower suite executes the independent Python verifier. The upstream Lean certificate is a data input to that suite. The Lean suite compiles the four modules under lean/, the [experimental lemmas](experimental/QuarterReview.lean) and the [upstream certificate](checks/.replay_9a79fe57/Certificate.lean) separately. The full Python suite also runs the [experimental arithmetic checks](experimental/check_bounds.py).

The finite scripts in [checks](checks) include helper modules, historical comparisons and search workers. The [runner](verify.py) defines exactly which entry points execute.

## Equation crosswalk

In historical audit notes use the mathematical subject to identify a formula. Quoted line numbers predate the packaged revisions. Run the scripts from the repository root with `python -B checks/<script>.py`. The [alternative tensor review](audits/cycle5_tensor_review.md) uses different constants and indexing.

| Step | [Detailed paper](paper/fifth_root.pdf) | [Short proof](paper/cycle5_reviewed_upper.pdf), [supplement](supplement/cycle5_fifth_root.md) and [unified upper argument](paper/source/upper.tex) |
|---|---|---|
| Group estimate | (1) | End of iteration |
| Integer estimate | (2) | (1) |
| Diagonal stop | Preparation lemma | (2) |
| Initial moment, sift, flatness, translated concentration | (3)–(6) | (3)–(6) |
| Rare-event estimate | (9) | (7) |
| Shift-set size and difference estimate | (7), (8) | (8), (9) |
| Spectral mass | Proof of density increment | (10) |
| Phase tolerance | (10) | Local phase argument |
| Net increment | Density increment argument | (11) |

The [phase checks](checks/audit5_phase_gain.py) include exact finite Fourier sums by orthogonality and numerical phase diagnostics with floating-point tolerances. The analytic estimates are proved on paper. The [Bohr checks](checks/audit5_bohr_prep.py) compare squared thresholds using rational bounds in both directions. The [carry checks](checks/cycle5_integer_carry.py) search up to the tightened block limit. The asymptotic grouping argument is in [Section 12.3](paper/source/carries.tex).

## Review decisions, 14 December 2026

The stopping order in the detailed overview now satisfies
\(p\ge\max\{64,\epsilon M/(2(j+1)\ln(2M))\}\).
The proof needs an upper bound on \(1/p\). The floor matters even though the theorem stays the same. The surrounding comparison also uses upper bounds on the sift cost.

The following choices are intentional.

- The harmonic estimate uses an absolute implied constant. For every \(j\ge1\), \(\sum_{i=1}^j1/i\le1+\ln j\le\ln(2j)/\ln2\).
- Symbols in the information argument and the binary logarithm in the longer-progression section have local scope. The box proof uses the narrower band with denominator \(64\pi e\). Relative to \(16\pi e\), the loss of a factor four in width only affects the absolute constant.
- Original audits retain their historical language. Current paths and notation are given above. The early research chronology is described in the [research guide](docs/RESEARCH_GUIDE.md).
- The [workflow](.github/workflows/review.yml) installs elan and then requests the compiler pinned by the project. The expensive tower replay runs on manual dispatch. A push or pull-request run alone supplies no tower evidence.

The local revision checks included the full Python suite, the six Lean files with warnings treated as errors, the two cycle-one lower checks, cycle-two lower, cycle-four geometry and the closed six-label DAG from the repository root. The phase, Bohr and integer-carry checks were rerun separately after the last refinements. The two synthetic Bohr jumps pass the endpoint tests and fail only at intermediate dilations. The integer-carry examples also compare exact histogram counts for dimensions exceeding \(K\). Older files under evidence retain their original dates and scope.
