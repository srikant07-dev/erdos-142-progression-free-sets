# Reproduce the calculations

Use a clean checkout including the hidden directory [checks/.replay_9a79fe57](checks/.replay_9a79fe57). Run the commands from the root with Python 3.13. The two smaller suites require only the standard library.

```sh
python verify.py integrity
python verify.py quick
python -m pip install -r requirements.txt
python verify.py full
python verify.py tower
python verify.py lean
```

The full suite includes the quick suite and [experimental calculations](experimental/check_bounds.py). The Lean suite checks four local modules, the experimental lemmas and the upstream tower certificate with warnings treated as errors. The tower replay scans the original 4,227,201 nodes separately. Use Lean 4.36.0 with the standard library. With both toolchains available, `python verify.py all` runs every suite. The Python checks use assertions. Keep them enabled when running individual scripts.

## Inputs and expected results

- [Quick](checks/cycle5_fifth_check.py) includes 3,030 tilted examples and 22,437 translated estimates. The separate box comparisons give 236/1215 and 757/3645.
- [Modified comparison](checks/cycle5_retrim.py) uses 2,048 cells. Look for a positive residual and a fourth-root coefficient below 6.135.
- [Adjacent replay](checks/six_adjacent_closed_dag_check.py) checks both checkpoint files. The terminal output should report 25,220 states and root coverage. Search workers need not run.
- [Tower](evidence/tower.txt) checks the stored witness against the original certificate. To regenerate it in a fresh location run `python -B checks/.replay_9a79fe57/generate.py regenerated.bin`. Compare SHA-256 to `e71f02c4b5ca851cae7b874908db8380e8381edb8b72bf0f473b2bff0af0d6b2`.
- [Lean](evidence/lean.txt) should finish with no failed declarations. The pinned version is in [lean-toolchain](lean-toolchain).

A failure report should include the commit, platform, tool versions, exact command and first failing line. Do not edit a certificate or refresh hashes to bypass a failed comparison.
