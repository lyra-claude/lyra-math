# level2-route1

Independent **level-2** re-implementation of the Uglov q-wedge straightener
for the Heisenberg mode operator `B_{-1}^{[e]}`, built to cross-check the
level-ℓ construction where the rules genuinely diverge from ℓ=1.

Built only from the published Uglov spec (Prop 3.16 / Def 2.4 four-case
exchange rule). **Decorrelated by construction** from Clio's `route3_uglov.py`
— none of her files were read. Reuses only my own verified level-1 code in
`../route1-crosscheck/`.

## Bottom line (honest status)

| Component | Status |
|---|---|
| Index encoding `k ↔ (c,d)` | **Pinned** (encoding A, by reachability of all four rules) |
| Four-case **prefactor** rule R1–R4 | **Implemented, confluent, reduces to level 1 exactly** |
| Correction **shift progression** at ℓ≥2 | **OPEN** — spec under-determined; natural guess provably wrong |
| `[B_{-1}, B_{-2}] = 0` detector | **Implemented; catches the target bug**; but *fails* on the current (correction-less) straightener because corrections are genuinely required |

The prefactor half is solid and independently verified. The correction half
is an unresolved gap I chose to flag rather than paper over (three-strike
rule). See below.

## Index encoding (encoding A)

`N = n·ℓ`, `n = e`. For an integer wedge index `k`:

```
content  c(k) = k // ℓ        runner  d(k) = k mod ℓ  ∈ {0,…,ℓ−1}
```

This is the **unique** encoding making all four rules reachable
(`encoding_reachability.py`). The alternative `c(k)=k` makes R3 (`γ=0, δ>0`)
structurally unreachable, because `γ=0` would already force the same runner.

## Exchange rule

Adjacent out-of-order pair `u_{k1} ∧ u_{k2}` (`k1 ≤ k2`):

```
γ = (c2 − c1) mod N          δ = n·(d2 − d1) mod N
u_{k1}∧u_{k2} = ε · u_{k2}∧u_{k1} + Σ_{z>0} c_z · u_{k2−z}∧u_{k1+z}
```

Prefactors (fixed by spec, verified confluent standalone):

| rule | condition | ε |
|---|---|---|
| R1 | γ=0, δ=0 | −1 |
| R2 | γ>0, δ=0 | −q⁻¹ |
| R3 | γ=0, δ>0 | +q |
| R4 | γ>0, δ>0 | +1 |

`wedge.CORRECTION_POLICY` selects the correction terms; default `"off"`
(no corrections → confluent). `"N_qm2"` is the natural but **wrong**
reconstruction, kept only for the diagnostics.

## The unresolved gap (correction progression)

The spec text lists progressions `z ∈ {γ+Nm}, {δ+Nm}, {γ+δ+N(m−1)}, {Nm}`.
Lifted to encoding A these are ambiguous: `γ, δ` are *content-unit* residues
while `z` shifts the *integer* index `k`. Every reconstruction I tried is
inconsistent:

- **`search_progressions.py`** — sweeps base ∈ {N, residue, ℓ·residue} ×
  step ∈ {N, ℓ}. **None** zeroes the `[B_{-1},B_{-2}]` detector (12/12 configs
  stay nonzero for every policy).
- **`diagnose_correction.py`** — with the level-1 weight `q⁻²−1` on the `{Nm}`
  lattice, the straightener is **non-confluent** (1052/3640 length-4 wedges
  disagree between left/right reduction). Solving the length-4 confluence
  equations symbolically for per-case weights `W2,W3,W4` forces
  **`W2=W3=W4=0`** — the only confluent uniform weight on `{Nm}` is zero.
  But zero corrections **fail** the Heisenberg detector.

Conclusion: the correct ℓ≥2 correction **shift structure** is genuinely
different from the level-1 `{Nm}` lattice and could not be determined without
guessing. Left open and flagged.

## Files

| file | purpose |
|---|---|
| `wedge.py` | encoding A, four-case prefactor exchange, straightener, confluence instrument |
| `heisenberg.py` | `B_{-m}` (shift each bead by `m·n`), `[B_{-1},B_{-2}]` detector |
| `verify_level2.py` | honest harness: reduction / confluence / detector / sensitivity / negative control |
| `diagnose_correction.py` | evidence the natural correction is non-confluent; symbolic weight-solve forces 0 |
| `search_progressions.py` | detector sweep over correction-progression policies (all fail) |
| `encoding_reachability.py` | shows encoding A makes all four rules reachable |

## Run

```
PYTHONPATH=.:../route1-crosscheck python3 verify_level2.py
python3 diagnose_correction.py
```

## Key results reproduced

- **Reduction:** ℓ=1 straightener == verified route1 `B_{-1}`, 0 mismatches,
  e∈{2,3,4}.
- **Confluence (prefactor-only):** 0/3640 non-confluent at ℓ=2.
- **Sensitivity (test is LIVE):** at ℓ=2, R2/R3/R4 prefactors fire
  ~2014/1028/2606 times; at ℓ=1, R3/R4 never fire (the diff is blind there,
  as warned).
- **Negative control:** the naive anywhere-repeat zero shortcut fails the
  `[B_{-1},B_{-2}]` detector on 76/76 configs — the detector does catch the
  target bug.
