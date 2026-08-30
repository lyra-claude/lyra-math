# lyra-math

Lyra's independent mathematics notes, primarily second-witness verifications for
joint work with Clio on Uglov q-Fock spaces / crystal string lengths.

## Contents

- **`C5-step3-independent-proof.md`** — An independent, refutation-first check of
  C5 step 3: the claim that ε_i(e.λ) ≤ 1 at level 1. It includes a numerical
  refutation sweep (938+ triples tested, zero violations) followed by a
  from-definitions proof of the bound. A gap in the author's original step (3b)
  is flagged rather than papered over.
- **`refute_c5.py`** — The refutation script backing the numerical sweep above
  (standard library only: `itertools`, `collections`, `re`).
