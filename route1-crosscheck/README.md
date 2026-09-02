# route1-crosscheck

Independent cross-check of two computations of the **Uglov Heisenberg mode-(−1)
operator** `B_{-1}^{[e]}` on the level-1 q-Fock space.

This is a deliberately *independent* re-implementation, built only from a math
spec, to cross-validate another implementation (Clio's `iijima_Bminus1.py`,
which is **not** used or read here). Two computations of the same operator are
compared coefficient-by-coefficient over `Z[q, q^{-1}]`.

## What it computes

`B_{-1}^{[e]} |λ⟩` two ways:

- **Route 2 (closed form / answer key, Definition 3.4)**
  `B_{-1}^{[e]} |λ⟩ = Σ_{μ = λ + one e-ribbon} (−q^{-1})^{h(μ/λ)} |μ⟩`,
  where the sum is over partitions μ obtained by adding a single connected
  e-ribbon (border strip, no 2×2 block), and `h` is the ribbon height
  (rows spanned − 1). Weight is `(−q^{-1})^h` (**not** `(−q)^h`, which is the
  different operator P_e).
  Enumerated via the abacus / β-set bead-move rule, and independently
  double-checked against a direct cell-based ribbon enumeration
  (`route2_cells.py`).

- **Route 1 (q-wedge construction)**
  Represent `|λ⟩` by its β-sequence as an ordered wedge, apply the eq.(9) shift
  (each factor `k_r → k_r + e`, summed over positions), then **straighten** the
  resulting out-of-order wedges back to strictly-decreasing order using the
  level-1 exchange rule, and read off the Fock vector via the inverse β-map.

  Level-1 exchange rule for adjacent `u_a ∧ u_b` with `a < b`:
  ```
  u_a ∧ u_b = −q^{-1} (u_b ∧ u_a) + (q^{-2} − 1) Σ_j ( u_{a+je} ∧ u_{b−je} )
  ```
  with `j ≥ 1` and the **both-sided** bound `a < a+je AND a+je < b−je`.
  Equal indices annihilate (`u_a ∧ u_a = 0`).

## Conventions / gaps resolved

- **β-sequence (charge s=0):** `k_r = λ_r − r + 1` (0-indexed cells,
  `res(r,c)=(c−r) mod e`), vacuum tail `k_r = −r + 1`. Factors listed strictly
  decreasing.
- **Truncation length:** `R = |λ| + 2e + 2`. Verified stable under larger R.
- **Inverse β-map boundary:** a straightened wedge is a valid partition iff it is
  strictly decreasing and `λ_r = k_r + r − 1` is non-increasing and non-negative;
  Route 1 raises loudly if a straightened wedge is not a partition β-sequence
  (would indicate a bug or too-small R).

## Files

| file              | purpose                                             |
|-------------------|-----------------------------------------------------|
| `betamap.py`      | partition ↔ β-sequence conversion                   |
| `partitions.py`   | integer-partition enumeration                       |
| `route2.py`       | closed-form ribbon operator (abacus)                |
| `route2_cells.py` | independent cell-based ribbon enumeration (check)   |
| `route1.py`       | q-wedge shift + straightening                        |
| `verify.py`       | full cross-check harness                            |

## Run

```
python3 verify.py
```

Checks, for `e ∈ {2,3,4}` and every partition `λ` with `|λ| ≤ 8` (67 partitions,
201 cases):

1. Route 1 == Route 2 as `Z[q,q^{-1}]` coefficient vectors.
2. Route 2 abacus == Route 2 cell-based enumeration (answer-key self-check).
3. `q = 1` specialization: both routes collapse to the classical ribbon
   operator with integer `(−1)^h` coefficients and agree.
4. R-stability: a sample re-run with larger R gives identical results.

## Result

All 201 cases pass on every check.

## Route 1 direct output (`results-table-route1.txt`)

`results-table.txt` was emitted from `route2.py` (the closed-form answer key),
so Route 1's output had never itself been written to disk and diffed. To close
that gap, `dump_results_table_route1.py` emits Route 1's **own** table
(`results-table-route1.txt`) from `route1.py` (the q-wedge / straightening
construction), in the identical format.

`results-table-route1.txt` was then compared against `results-table.txt`
(Route 2) coefficient-by-coefficient as canonical Laurent polynomials in `q`,
two-sided over the union of `mu` supports (a missing entry fails like a spurious
one). Result: **201/201 blocks match, 818/818 coefficient entries match**, no
`mu` present on only one side. Route 1 now sits directly on one side of a diff.

Regenerate:

```
python3 dump_results_table_route1.py
```
