# From the question to the proofs

Start with the [claim register](../RESULTS.md). For a fixed length, a relative error tending to zero in the size is equivalent to an additive error tending to zero in the logarithmic loss. Neither exponent in the overview supplies this precision.

## Why the upper argument needs a moving mean

On the surviving square the Gram kernel is nearly constant in a high moment. For a translated square the shift cancels when two translated vectors are paired. This yields the one-sided comparison in the tensor argument. Replacing the two variables in turn centers the estimate at the shifted mean. A reviewer can check the distinction directly in [equations (5)–(9)](../paper/source/upper.tex).

```mermaid
flowchart TD
  A[Bohr preparation] --> B[Correlation moment]
  B --> C[Tilted intersection]
  C --> D[Two-sided moment control]
  D --> E[Translated concentration]
  F[Lean tensor inequality] --> E
  E --> G[Rare-event sampling]
  G --> H[Local Fourier covering]
  H --> I[Density increment and rank sum]
  I --> J[Theorem A]
  J --> K[Theorem E]
  L[O'Bryant construction] --> K
```

## How to review the construction

1. Check [the upstream comparison](../THIRD-PARTY.md) at the original displacement.
2. Inspect the [transport of the gain](../supplement/cycle4_geometry.md) and [terminal interval](../supplement/cycle5_terminal.md).
3. Verify the [larger trim](../supplement/cycle5_retrim.md) and trace the weights through [§10](../paper/source/geometry.tex).

Appendix A compares earlier constructions. Taking the best coefficient from each row would combine incompatible parameters.

## Historical notes

The [study index](STUDY_INDEX.md) links primary evidence first. Earlier notes in the supplement and audits retain their own numbering and occasional references to exploratory files outside this edition. The unified paper and [current corrections](../CHANGELOG.md) govern the statements under review.
