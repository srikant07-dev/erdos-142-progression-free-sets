# Closed adjacent-missing six-label centered-box certificate

1 December 2026. The adjacent missing pair orbit in the six-label cube now satisfies the centered-box upper bound \(125/729\), under the same box assumptions and necessary cyclic cuts as six_adjacent_reduced_worker_theorem.md. This is not a theorem about arbitrary measurable torus sets or unrestricted r_4.

The historical 21689-state, eight-frontier checkpoint is preserved as six_adjacent_reduced_worker_21689_checkpoint.json.gz. Resuming the existing solver for at most 50 seconds and 100000 nodes exhausted the frontier after 3531 additional states. Current checkpoint six_adjacent_reduced_worker_checkpoint.json.gz: 25220 nodes, 3674 planar prunes, 15183 exact prunes, 6363 branch nodes, zero empty nodes, no witness, empty frontier. The largest exact leaf is 8000000/360^3=125/729.

A new bottom-up verifier, six_adjacent_closed_dag_check.py, checks all 25220 canonical states, not merely the completion flag. It checks the root, symmetry invariance of the 404 necessary disjunctions, allowed cap values, signatures and historical inclusion. For each node, ordered by increasing sum of caps, it establishes the planar dual bound or the exact separately multilinear vertex maximum, or finds a necessary disjunction every alternative of which leads to an already verified child or implies another such alternative. Strictly decreased cap sum guarantees well-founded induction. The exact graph basis generator and previously verified planar profiles are shared with prior work. The verifier independently implements the planar bound and branch coverage and does not replay DFS. An initial verification attempt unnecessarily required a clause violated by its chosen maximizer; a different tied maximizer could prevent that test from identifying the actual covering clause. The corrected verifier requires only strict tightening and complete logical coverage, which are sufficient.

Final run:
python -B six_adjacent_closed_dag_check.py
PASS: all 25220 nodes; root covered; exact leaf 8000000 / 46656000 {'planar': 3674, 'exact': 15183, 'branch': 6363, 'empty': 0}

The two historical open-frontier checkers now refer to the preserved 21689-state checkpoint so their statements remain meaningful. The other two six-label missing-pair orbits and the seven/eight-label problems are not settled by this certificate.
