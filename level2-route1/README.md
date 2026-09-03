# level2-route1

Independent **level-2** re-implementation of the Uglov q-wedge straightener
for the Heisenberg mode operator `B_{-1}^{[e]}`, built to cross-check the
level-ℓ construction where the rules genuinely diverge from ℓ=1.

Built only from the published Uglov spec (math/9905196, Prop. `p:RULES` —
four-case exchange rule R1–R4 with the exact correction shift progressions).
**Decorrelated by construction** from Clio's `route3_uglov.py` — none of her
files were read. Reuses only my own verified level-1 code in
`../route1-crosscheck/`.

## Bottom line (status)

| Component | Status |
|---|---|
| Index decomposition `k = c + n(d−1) − nℓμ` | **Uglov's own**; all four rules reachable |
| Four-case **prefactor** rule R1–R4 | **Implemented, confluent, reduces to level 1 exactly** |
| **Correction progressions** R2/R3/R4 (ℓ≥2) | **Implemented exactly** from Prop. `p:RULES`; exact Laurent polynomials |
| `[B_{-1}, B_{-2}] = 0` detector | **PASSES** 76/76 over the ℓ=2 census (was 0/76 with corrections off) |
| `[e_i, B_{-1}] = 0` detector | **Deferred** — needs the Chevalley `e_i` action (not a quick add) |

The correction gap that was previously open is now **closed** with the exact
coefficients from the primary source. The Heisenberg mode shifts each bead by
`m·N` (`N = n·ℓ`), not `m·n`; at ℓ=1 these coincide so level-1 is unchanged.

The `m·N` normalization is **not tuned**: it is Uglov's own definition of the
mode operator `B_m`, eq. `(e:Bo)` in the primary source (`cbf4.tex:997`). We
adopt it directly. The `[B_{-1},B_{-2}]=0` detector — which passes with `m·N`
and fails with `m·n` — is therefore a downstream **consistency check**
confirming we implemented Uglov's definition correctly; it is *not* the reason
we chose `m·N`. The definition comes first (Uglov); the detector is confirmation.

**Unconditional commutativity on `Λ^r`.** On the space `Λ^r` where we actually
compute, the center `Z` of the affine Hecke algebra is commutative, so *all*
the `B_m` commute with one another unconditionally — `[B_{-i},B_{-j}]=0` for all
`i,j` (`cbf4.tex:995,1187`); this does not rely on the semi-infinite statement.
That gives additional **free, untuned** detectors beyond `[B_{-1},B_{-2}]`,
e.g. `[B_{-1},B_{-3}]=0` and `[B_{-2},B_{-3}]=0`. These are confirmed on a small
census (4/4); a wider sweep is pending.

## Index decomposition (Uglov's own)

`N = n·ℓ`, `n = e`. Each integer index `k` is written uniquely as
`k = c + n(d−1) − nℓμ` with `c ∈ {1,…,n}`, `d ∈ {1,…,ℓ}`, `μ ∈ ℤ`:

```
content  c(k) = ((k−1) mod n) + 1  ∈ {1,…,n}
runner   d(k) = (((k−c)//n) mod ℓ) + 1  ∈ {1,…,ℓ}
```

This is the decomposition in which Prop. `p:RULES` states its coefficients,
and it makes all four rules reachable.

## Exchange rule

Adjacent out-of-order pair `u_{k1} ∧ u_{k2}` (`k1 ≤ k2`):

```
γ = (c2 − c1) mod N          δ = n·(d2 − d1) mod N
u_{k1}∧u_{k2} = ε · u_{k2}∧u_{k1} + Σ (correction terms)
```

Prefactors (fixed by spec, verified confluent):

| rule | condition | ε |
|---|---|---|
| R1 | γ=0, δ=0 | −1 |
| R2 | γ>0, δ=0 | −q⁻¹ |
| R3 | γ=0, δ>0 | +q |
| R4 | γ>0, δ>0 | +1 |

## Correction progressions (exact, Prop. `p:RULES`)

Each progression emits terms `u_{k2−a(m)} ∧ u_{k1+a(m)}` while the wedge stays
strictly descending, stopping at the first `m` where it is not.

- **R2** (`γ>0, δ=0`): `+(q⁻²−1)Σ_{m≥0} q⁻²ᵐ` on shift `γ+Nm`, and
  `−(q⁻²−1)Σ_{m≥1} q⁻²ᵐ⁺¹` on shift `Nm`.
- **R3** (`γ=0, δ>0`): `+(q²−1)Σ_{m≥0} q²ᵐ` on shift `δ+Nm`, and
  `+(q²−1)Σ_{m≥1} q²ᵐ⁻¹` on shift `Nm`.
- **R4** (`γ>0, δ>0`): four progressions with prefactor `(q−q⁻¹)`; the
  coefficients `(q^{2m+1}+q^{−2m−1})/(q+q⁻¹)` (shifts `δ+Nm`, `γ+Nm`, m≥0) and
  `(q^{2m}−q^{−2m})/(q+q⁻¹)` (shifts `γ+δ−N+Nm`, `Nm`, m≥1) are **exact Laurent
  polynomials** — the `/(q+q⁻¹)` divisions cancel exactly (verified by
  `sympy.cancel`; straightening uses `cancel`, not `expand`, so they collapse).

`wedge.CORRECTION_POLICY` defaults to `"uglov"` (the exact terms above).
`"off"` (prefactor-only) and `"N_qm2"` (a wrong reconstruction) are kept only
for the diagnostics that show corrections are genuinely required.

## Files

| file | purpose |
|---|---|
| `wedge.py` | Uglov `(c,d)` decomposition, four-case exchange with exact corrections, straightener (cancel), confluence instrument |
| `heisenberg.py` | `B_{-m}` (shift each bead by `m·N`), `[B_{-1},B_{-2}]` detector |
| `verify_level2.py` | harness: reduction / confluence / detector / sensitivity / negative control |
| `diagnose_correction.py` | legacy diagnostic (naive-correction non-confluence evidence) |
| `search_progressions.py` | legacy detector sweep over reconstruction policies |
| `encoding_reachability.py` | reachability of all four rules under the decomposition |

## Run

```
PYTHONPATH=.:../route1-crosscheck python3 verify_level2.py
```

## Key results reproduced

- **`[B_{-1},B_{-2}]=0` detector: 76/76 ZERO** at ℓ=2 (e∈{2,3}, |λ|≤5,
  charges {0,1}) — the decisive test. Was 0/76 with corrections off.
- **Reduction:** ℓ=1 straightener == verified route1 `B_{-1}`, 0 mismatches,
  e∈{2,3,4}.
- **Confluence:** 0 non-confluent at ℓ=2 (left- vs right-inversion agree).
- **Sensitivity (test is LIVE):** at ℓ=2 all of R2/R3/R4 fire with ≥1 nonzero
  correction term; at ℓ=1, R3/R4 never fire (δ≡0 there).
- **Negative control:** the naive anywhere-repeat zero shortcut fails the
  detector on 76/76 configs — the detector still catches the target bug.
