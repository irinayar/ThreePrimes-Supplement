# ThreePrimesIIIJournal supplement (programs and recorded outputs)

Independent numeric checks (18 December 2026, America/Phoenix) supporting two parts of
`ThreePrimesIIIJournal.tex`, the trimmed journal draft combining the three-base diagonal-density
theorem (from `ThreePrimes.tex`) with the witness-constant bound of `ThreePrimesIII.tex`. Both
programs were written and run by Claude; neither has been run or reviewed by another author. The
article itself is not part of this repository.

## Programs, what they support, recorded outputs

| Program | Supports | Recorded output |
|---|---|---|
| `check_ninerad_margins.py` | Theorem "eventual lower bound for `K`" (Section 4): the numeric margins `(1+r)/(1-r) < e^0.43` and `e^1.32 < (1-r)/r` at `r = 1/5` and `r = 1/10`, and `U/L > 9/4`, giving `K >= 9` and `K >= 19` | `check_ninerad_margins.txt` |
| `check_k14_loggap.py` | The conditional `K >= 14` remark of the Concluding remarks (Section 6): (1) the log-gap formula, including the spurious extra factor `b` that an earlier draft had, caught by ChatGPT and confirmed here against an actual convergent of `sqrt(ln3/ln2)`; (2) the rounding construction `k = round(sqrt(ln3/g))` driving `k^2 g -> ln3` within the stated bound `sqrt(g ln3) + g/4`; (3) the resulting zone-merging arithmetic at `r = 1/5`, confirming the ratio `2.8/0.2 = 14` | `check_k14_loggap.txt` |

## Requirements

Python 3 with `mpmath` (used for `check_k14_loggap.py`'s 50-digit precision; `check_ninerad_margins.py`
needs only the standard library). Both run in well under a second and use negligible memory.

## Lean

The elementary zone-covering arithmetic behind the `K >= 9` / `K >= 19` theorem (not the `K >= 14`
remark, which is conditional and not formalised) is formalised separately, in the public repository
`irinayar/MyPseudotopology-Lean` (`LeanCheck/ThreePrimesNineRadM83.lean`, reusing
`ThreePrimesTwoLevelsM79`; commit `6bbfb88`). It is not copied here.
