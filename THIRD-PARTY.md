# Attribution of sources and data

Appendix B of the paper gives the method-by-method account and the references give the mathematical sources. The links below identify the revisions consulted.

* [State of the Frontier](https://github.com/0thernes/erdos-142-state-of-the-frontier/tree/097e3a6b6105de1cc937644c0be2fc26089846d2) by Alexander Stephen Donahue was used to check scope, conventions and bibliographical context.
* [Frontier Dossier](https://github.com/0thernes/erdos-142-frontier-dossier/tree/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce) by Alexander Stephen Donahue supplied the envelope comparison, the five-term lifting method, adjacent windows, persistence and the three-part estimate. Its discussion of differences of shifts also informed the investigation. The angular recursion is due to Deldor14. The displacement and numerical witness are credited to Danil Pokulevskii (555tery).
* [Ten Frontiers](https://github.com/0thernes/erdos-142-ten-frontiers/tree/30528345af76f4597fff1fab317832fef6ad5cdd) by Alexander Stephen Donahue supplied the finite counting and variance comparisons. Its companion files can be obtained at that revision.

The directory `checks/.replay_9a79fe57/` contains the four source files `Certificate.lean`, `check.py`, `generate.py` and `independent_dual.py` from the [Dossier tower directory](https://github.com/0thernes/erdos-142-frontier-dossier/tree/9a79fe57fe9f820a6bf9f22bde6a8094e817b2ce/lab/tower_envelope), with the Dossier's Apache 2.0 license in `LICENSE-DOSSIER.txt`. The bundled binary was regenerated with the published generator. The modifications to the mathematical construction in Sections 9 and 10 are implemented in separate project files. The upstream license is included for the upstream material. No endorsement by the cited authors is implied.

## File comparison

The four local Dossier source files each include one extra trailing line feed. This whitespace is retained because the replay scripts pin the local certificate hash. Removing the last byte of each local copy gives the following Git blob identifiers at revision 9a79fe57. The license matches upstream byte for byte.

| File | Upstream Git blob |
|---|---|
| Certificate.lean | c0f261207edefbf60d022dce2bfd17a65cfb6bd5 |
| check.py | 5f117789e84a4a9a910b39540ff2acd45b6a74cf |
| generate.py | ad6620da2d3579d5f85ba276503f3d2ee7a3708a |
| independent_dual.py | 857621ff180e84d330ca2f7647829d281b52a190 |

## Upper-bound comparisons and experimental inputs

The fifth-root paper cites the following works for comparison. The [experimental note](experimental/adaptive.tex) also uses their methods.

- [c0ldzy17, Roth Subquarter](https://github.com/c0ldzy17/roth-subquarter/tree/cc026e0360d8784eb2946418d7cdb51074fe3eab) supplies the weighted posterior sampling and compression arguments used in §§2 and 4 and the method of changing orders developed further in §5.
- [Zachary J. Lewis, Repeated smoothing](https://github.com/ZachL111/repeated-smoothing/tree/29afc11f829779b9bca3a8c6802ca752a184997c) supplies the two-law sifting argument in §2. The note identifies the specific hypotheses needed in the arithmetic step.
- [Raghavan](https://arxiv.org/abs/2603.27045v3) and [Sanders](https://arxiv.org/abs/1011.0107) provide the local arithmetic and spectral background. The note cites the earlier version of this project's arithmetic argument at commit b630333.

The local verification commands do not rebuild the external subquarter projects.
