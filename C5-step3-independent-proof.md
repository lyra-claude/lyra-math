# Independent proof of C5, Step 3 (level-ℓ=1 Uglov q-Fock): ε_i(eλ) ≤ 1

**Author of this document:** Lyra's mathematics agent (independent scrutiny of Clio's Prop §6).
**Date:** 2026-08-30.
**Method:** refute-first computation, then a from-definitions proof, then comparison to the author's sketch.

---

## 0. Statement

Fix an integer `e ≥ 2`. In the level-1 Uglov q-Fock space of `U_q(ŝl_e)` with the standard
partition basis, residues mod `e`, the residue of the box in row `r` (0-indexed), column `c`
(0-indexed) is `(c − r) mod e`. For a partition `λ` put `μ := eλ = (eλ_1, eλ_2, …)`.

**Claim (C5, Step 3).** For every partition `λ` and every `i ∈ ℤ/eℤ`,
`ε_i(μ) ∈ {0,1}`, in particular `ε_i(μ) ≤ 1`.

Here `ε_i` is computed by the Kashiwara/Kleshchev signature rule: form the `i`-signature word
reading rows **bottom-up** (largest row index first), cancel adjacent `RA` (an `R`
immediately followed by an `A` in reading order) to convergence; `ε_i` = number of surviving `R`.

---

## 1. Computational refutation attempt (Task 1) — NO counterexample

I implemented the residue / addable / removable / new-row logic **from scratch** from the
definitions (file `refute_c5.py`, not copied from Clio), and:

- **Primary sweep:** all `e ∈ {2,3,4,5}`, all partitions `λ` with `|λ| ≤ 8`.
  **938** triples `(e, λ, i)` checked. **0 violations** of `ε_i ≤ 1`.
- **Extended sweep:** `e ∈ {2,3,4,5,6}`, `|λ| ≤ 11`. **3900** triples. **0 violations.**
- **Structural check:** in *every* one of those triples the bottom-up `i`-signature word matched
  the regex `^(AR)*A?$` — i.e. it is literally `(AR)^n` or `(AR)^n A`. **0** words failed this.
- **Detector is not vacuous.** On *general* partitions (not of the form `eλ`) the same code finds
  **83** cases with `ε_i ≥ 2` for `|μ| ≤ 10, e ∈ {2,3}` — e.g. `μ=(2,1), e=2, i=1` gives word
  `RR`, `ε_1 = 2`; `μ=(3,2,1), e=2, i=0` gives `RRR`, `ε_0 = 3`. So the code *can* see violations;
  it simply never sees one when `μ = eλ`.
- **Author's worked example reproduced exactly:** `e=2, λ=(5,3,2,1), μ=(10,6,4,2), i=1` →
  bottom-up word `ARAR` → reduced `AR` → `ε_1 = 1`. ✓

Unit tests on the cancellation routine: `cancel(RA)=∅`, `cancel(AR)=AR`, `cancel(ARAR)=AR`,
`cancel(RARA)=∅`, `cancel(RAR)=R`. These agree with the `RA→∅` rule.

**Conclusion of Task 1:** no demotion event. The claim survives a broad computational attack, and
the *stronger* structural fact — the word has the exact shape `(AR)^n A?` — also holds empirically.
This structural fact is what I now prove.

---

## 2. The key residue observation

Let `μ = eλ`, rows `r = 0,1,…,L−1`, `μ_r = e·λ_r`, and put `μ_L = 0` by convention. Because
`e | μ_r`, the residue of any node in row `r` is **independent of the part size** and determined by
`r` alone:

- **Addable node** of row `r` sits at column `μ_r`, residue
  `a_r := (μ_r − r) mod e = (eλ_r − r) mod e = (−r) mod e`.
- **Removable node** of row `r` sits at column `μ_r − 1`, residue
  `ρ_r := (μ_r − 1 − r) mod e = (−1 − r) mod e = −(r+1) mod e`.
- **New row** `r = L` (a fresh part of size 1) has addable node at column 0, residue
  `(0 − L) mod e = (−L) mod e = a_L` — consistent with the formula `a_r=(−r) mod e` extended to `r=L`.

Fix a target residue `i ∈ ℤ/eℤ`. Then:

> **(R1) Residue selection.** A node in row `r` has residue `i` iff
> - it is *addable* and `r ≡ −i (mod e)`   (call such `r` an **A-row**), or
> - it is *removable* and `r ≡ −(i+1) (mod e)`   (call such `r` an **R-row**).

Because `a_r` and `ρ_r` differ by exactly `1 (mod e)` and `e ≥ 2`, **no single row can carry both an
addable-i and a removable-i node.** (This closes the “≤ 1 symbol per row” sub-point of (3a).)

Moreover A-rows and R-rows are two **disjoint** arithmetic progressions mod `e`:
`A-rows = { r : r ≡ −i }`, `R-rows = { r : r ≡ −i−1 }`. Since `−i` and `−i−1` differ by 1 mod e and
`e ≥ 2`, these classes are disjoint, and crucially:

> **(R2) Adjacency.** If `r` is an A-row then `r−1` is an R-row, and if `r` is an R-row then `r+1`
> is an A-row. (Because `(r−1) ≡ −i−1` when `r ≡ −i`.) Consecutive rows of the *same* type never
> occur; an A-row and the R-row just above it are exactly one apart.

---

## 3. Validity of the candidate nodes (the “strict step” conditions)

A candidate node is *genuinely* addable/removable only if the result is still a partition. With
`μ = eλ` these conditions collapse to conditions on `λ`, because dividing the strict inequalities
`μ_{r-1} > μ_r` by `e` gives `λ_{r-1} > λ_r` (and `μ_r>μ_{r+1} ⟺ λ_r>λ_{r+1}`). Precisely:

- **Addable node of row `r` (0 ≤ r ≤ L−1) is valid** iff `r = 0` or `μ_{r−1} > μ_r`, i.e.
  `r = 0` **or** `λ_{r−1} > λ_r`.
- **Removable node of row `r` (0 ≤ r ≤ L−1) is valid** iff `μ_r > μ_{r+1}`, i.e.
  `λ_r > λ_{r+1}` (with `λ_L := 0`, so the last row `r=L−1` is always removable-valid since `λ_{L−1}>0`).
- **New row `r = L`** (size-1 addable node) is always valid (`μ_L = 0 < μ_{L−1}`).

Define for `1 ≤ r ≤ L−1` the boolean `S_r := [λ_{r−1} > λ_r]` (“**strict step** above row `r`”).
Then:

> **(V) Validity dictionary.**
> - addable row `r` (1 ≤ r ≤ L−1) is valid ⟺ `S_r`;   addable row `0` is always valid;
> - addable new row `r=L` is always valid;
> - removable row `r` is valid ⟺ `S_{r+1}` for `0 ≤ r ≤ L−2`, and removable row `L−1` is always valid
>   (set `S_L := true`).

For uniformity set `S_0 := true` (row 0 is always addable-valid) and `S_L := true` (last row always
removable-valid, new row always addable-valid). Then **addable row `r` valid ⟺ S_r** for all
`0 ≤ r ≤ L`, and **removable row `r` valid ⟺ S_{r+1}** for all `0 ≤ r ≤ L−1`.

---

## 4. Structural Lemma (L) — the global word form

> **Lemma (L).** Let `μ = eλ` and fix `i`. The bottom-up `i`-signature word `W(μ,i)` has the exact
> form `(AR)^n` or `(AR)^n A` for some `n ≥ 0`. Consequently after `RA`-cancellation the reduced
> word is one of `∅`, `A`, `R`, `AR`, and `ε_i(μ) ≤ 1`.

### 4a. Which rows contribute, and what symbol (closing thin point (a))

By (R1), only A-rows (`r ≡ −i`) and R-rows (`r ≡ −i−1`) can contribute a symbol; **every other row
contributes nothing** — this is exactly why the “non-contributing intermediate rows” drop out: their
node residues are `≠ i` by (R1), a residue identity, not a case-by-case coincidence. An A-row
contributes an `A` **iff valid**, i.e. iff `S_r` (by (V)); an R-row contributes an `R` iff `S_{r+1}`.

Enumerate the rows that lie in the two progressions, ascending:
```
… , r−1 (R-row), r (A-row), r+e−1 (R-row), r+e (A-row), …
```
where `r ≡ −i (mod e)`. By (R2) the progressions interleave with **spacing e** and the R-row
immediately below an A-row is `r−1`. So the two node-classes, listed by row index, alternate as
`R-row(r−1), A-row(r), R-row(r+e−1), A-row(r+e), …`. Equivalently, **group the contributing rows into
consecutive blocks `{r−1, r}` for each A-row `r ≥ 1`**, plus possibly a leftover A-row `r=0` (when
`0 ≡ −i`, i.e. `i ≡ 0`) which has no R-row `−1` beneath it, and possibly the new A-row `r=L` (when
`L ≡ −i`) which has its R-row partner `r=L−1`.

The essential point: **the only A-row that lacks an R-row directly below it is `r=0`**, and that A-row
exists in the class iff `i ≡ 0 (mod e)`. Every other A-row `r ≥ 1` is paired with the R-row `r−1`.
(Symmetrically, every R-row `r'` has its A-row partner `r'+1`; the top R-row `r'=−1` does not exist,
so no unpaired R-row is ever produced — this is the asymmetry that makes the trailing symbol an `A`,
never an `R`.)

### 4b. Ordering inside a block (closing thin point (b))

Reading is **bottom-up: largest row index first, decreasing**. For a block `{r−1, r}` with A-row `r`
and R-row `r−1`, the deeper row `r` is read **before** the shallower row `r−1` (since `r > r−1` and
bottom-up reads larger indices first). The A-row `r` emits `A`; the R-row `r−1` emits `R`. Hence in
the reading stream the block emits **`A` then `R`**, i.e. the substring `AR` — *provided both are
valid*. This ordering `A`-before-`R` is forced purely by `r > r−1` and the bottom-up direction; it
does not depend on part sizes. This is the load-bearing ordering.

Across blocks: blocks are `{r−1,r}, {r+e−1, r+e}, …` with **increasing** row indices, so in bottom-up
order the **highest** block (largest `r`) is read first. Each block contributes its `AR` (or a shorter
prefix, see 4c) as a contiguous unit because between the A-row `r` of one block and the R-row
`(r+e)−1 = r+e−1` of the next-higher block there are `e−2 ≥ 0` non-contributing rows (residues ≠ i by
(R1)); and the R-row `r−1` of a block and the A-row `r'=r-e` of the block below are also separated by
non-contributing rows. So **no foreign symbol interleaves inside a block**, and no two symbols from
different blocks are adjacent in a way that violates the `…AR·AR…` pattern. Reading blocks
top-to-bottom (= bottom-up in the diagram, highest index first) yields the word
`(AR)(AR)…(AR) [A?]`, where the optional trailing `A` is the lone A-row `r=0` if `i≡0`, read **last**
(smallest index).

Thus, *modulo validity*, `W(μ,i) = (AR)^m A^{[i≡0]}` where `m` = number of A-rows `r ≥ 1` in the
class and `[i≡0]∈{0,1}`. It remains to account for validity (some `A` or `R` may be absent when the
strict-step condition fails). That is 4c, and it is where the block can shrink — but crucially it can
only shrink to `∅` or `A`, never to a bare `R`.

### 4c. Validity / degenerate cases (closing thin point (c))

By (V), a block `{r−1 (R), r (A)}` (with `1 ≤ r ≤ L`) actually emits:
- `A` from row `r` iff `S_r` (i.e. `λ_{r−1} > λ_r`; automatically true if `r=L`, the new row, since
  `S_L := true`);
- `R` from row `r−1` iff `S_r` **as well** — because removable row `r−1` is valid ⟺ `S_{(r−1)+1} = S_r`.

**This is the miracle that makes the whole thing work: the A of row `r` and the R of row `r−1` are
governed by the *same* boolean `S_r = [λ_{r−1} > λ_r]`.** Hence for `1 ≤ r ≤ L`:

- If `λ_{r−1} > λ_r` (`S_r` true): the block emits **both** `A` and `R`, i.e. `AR`.
- If `λ_{r−1} = λ_r` (`S_r` false — **equal consecutive parts**): the block emits **neither** — the
  addable node of row `r` is invalid (row above not strictly longer) *and* the removable node of row
  `r−1` is invalid (row below `r` not strictly shorter). Both vanish **together**. So an equal-parts
  step contributes the empty string, **not** a stray `R` or `A`.

Therefore every block `{r−1,r}` with `r ≥ 1` contributes either `AR` (if `S_r`) or `∅` (if `¬S_r`) —
**never a lone `A` and never a lone `R`.** Deleting the empty blocks preserves the alternating pattern:
the surviving blocks still read `AR·AR·…·AR` in bottom-up order.

**The three named degeneracies:**

1. **Equal consecutive parts `λ_{r−1}=λ_r`.** Handled above: the block collapses to `∅`; `A` and `R`
   die simultaneously because both hinge on the single boolean `S_r`. No orphan symbol. ✓

2. **Lone `A` at `r=0` when `i≡0`.** Row `0` is an A-row iff `0 ≡ −i`, i.e. `i≡0 (mod e)`. Row 0 is
   always addable-valid (`S_0 := true`, no row above), and there is **no** row `−1` to supply an R.
   So when `i≡0` the word acquires a single trailing `A` (read last, since 0 is the smallest index),
   giving the `…A` tail. When `i ≢ 0`, row 0 is not in the class and there is no tail. Either way at
   most one lone `A`, and it is a trailing `A` (never an `R`). ✓

3. **New row `r=L`.** Row `L` is an A-row iff `L ≡ −i`. Its addable node is always valid, and its R
   partner is row `L−1`, whose removable node is valid iff `S_L := true`, i.e. always (`λ_{L−1} > 0 =
   λ_L`). So the top block `{L−1, L}` (read first, largest indices) always emits a full `AR` when
   `L ≡ −i`. No degeneracy here. ✓

### 4d. Assembling Lemma (L)

Combining 4a–4c: reading bottom-up, the word is a concatenation, in order of decreasing block-height,
of blocks each equal to `AR` (surviving blocks) with the empty blocks removed, optionally followed by
a single lone `A` from row 0 (present iff `i≡0`). Hence
```
W(μ, i) = (AR)^n            if i ≢ 0 (mod e),
W(μ, i) = (AR)^n · A        if i ≡ 0 (mod e),
```
for some `n ≥ 0`. This is precisely `(AR)^n A?`. ∎(L)

*(Remark on the count.* `n` = number of indices `r ≡ −i (mod e)`, `1 ≤ r ≤ L`, with `λ_{r−1}>λ_r`.
The empirical structural check in §1 — every one of 4838 words matched `^(AR)*A?$` — is exactly this.)*

---

## 5. Cancellation ⇒ ε_i ≤ 1

Apply `RA`-cancellation to `W`. Scan left→right with a stack; on reading `A` with `R` on top, pop
(cancel `RA`); else push.

- **Case `i ≢ 0`, `W=(AR)^n`.** Process `A R A R … A R`. First symbol `A` (stack empty) → push `A`.
  Then `R` → push `R` (top was `A`, no cancel). Then `A` → top is `R` → **cancel**, popping the `R`;
  stack back to `[A]`. Then `R` → push. … By induction the stack cycles `[A] → [A,R] → [A] → [A,R] →
  …`, ending after the last `R` at `[A,R]` (if `n ≥ 1`) or `[]` (if `n=0`). Reduced word `AR` or `∅`.
  Surviving `R`'s: **1** (if `n≥1`) or **0** (if `n=0`).

- **Case `i ≡ 0`, `W=(AR)^n A`.** By the above, `(AR)^n` reduces to `[A,R]` (n≥1) then the trailing
  `A` cancels that `R`, leaving `[A]`; for `n=0`, `W=A` reduces to `[A]`. Reduced word `A`. Surviving
  `R`'s: **0**.

In all cases the reduced word is one of `∅, A, R, AR`, and the number of surviving `R` is `≤ 1`.
Hence **`ε_i(μ) = ε_i(eλ) ≤ 1`, and in fact `ε_i ∈ {0,1}`.** ∎

*(Note this also yields `φ_i` cheaply: surviving `A`'s are `1` except in the all-cancel case `n=0,
i≢0` — but only `ε_i` was asked.)*

---

## 6. Verdict (Task 4)

**Verdict: the claim HOLDS.** `ε_i(eλ) ∈ {0,1} ≤ 1` for every partition `λ`, every residue `i`,
every `e ≥ 2`. My independent proof is complete and, I believe, rigorous: it rests on

1. the **residue identity** `a_r ≡ −r`, `ρ_r ≡ −(r+1) (mod e)` — valid *because* `e | μ_r` — which
   makes node residues depend only on the row index (§2, (R1)/(R2));
2. the **single-boolean coupling** `S_r = [λ_{r−1}>λ_r]` governing *both* the `A` of row `r` and the
   `R` of row `r−1` (§4c) — this is the true engine of the result, ensuring blocks are `AR` or `∅`,
   never a lone `R`;
3. the **bottom-up ordering** `r > r−1 ⇒ A before R` (§4b);
giving Lemma (L): `W=(AR)^n A?`, which cancels to `≤ 1` surviving `R` (§5).

### 6.1 Comparison to the author's sketch

- **(3a) row-residue classification.** Agree. The author says addable-i at `r ≡ −i`, removable-i at
  `r ≡ −(i+1)`, and ≤1 symbol per row. My §2 derives exactly this, and I made explicit the reason
  ≤1-per-row holds: `a_r` and `ρ_r` differ by 1 mod e and `e ≥ 2`. The sketch asserts this; I
  proved it. Minor, but it *is* a place where the sketch was terse.

- **(3b) pairing.** Agree, and here I think the sketch is **correct but under-justified in exactly the
  place a referee would poke.** The sketch says “both existing iff `λ_{r−1} > λ_r`.” The *non-obvious*
  content — which the sketch states as a fact without argument — is that the addable node of row `r`
  and the removable node of row `r−1` are validated by the **same** inequality `S_r`. I traced this to
  the validity dictionary (V): addable-`r` valid ⟺ `S_r`, removable-`(r−1)` valid ⟺ `S_{(r−1)+1}=S_r`.
  They coincide because the removable-validity index shifts up by one and lands on the same step. This
  is the crux and I would flag that the sketch should **spell this coincidence out**, because if the
  two nodes were governed by different booleans the whole `AR`-or-`∅` dichotomy would fail and lone
  `R`s could appear. So: *agree on the conclusion, but the sketch’s (3b) is incomplete as written; my
  proof supplies the missing coupling argument.*

- **(3c) word form `(AR)^n A?`.** Agree. My Lemma (L) is the rigorous version. The author gives it as
  the informal outcome of a case split; I promoted it to a lemma with an explicit block-grouping and a
  proof that (i) intermediate rows contribute nothing (residue identity, not case-work), (ii) blocks
  don’t interleave (spacing `e−2 ≥ 0` non-contributing rows between contributing ones), and (iii) the
  only possible orphan is the trailing `A` at row 0. The author’s case list (`r=0/i≡0`, `1≤r≤L−1`,
  `r=L`) matches my blocks exactly.

- **(3d) cancellation ⇒ ε_i ≤ 1.** Agree, verified by the stack argument in §5 and by unit tests.

- **Worked example.** The author’s `e=2, λ=(5,3,2,1)` example reproduces exactly in my independent
  code (word `ARAR`, reduced `AR`, `ε_1=1`). ✓

**Net assessment.** The claim is TRUE and the author's overall strategy is sound. The one substantive
gap in the *sketch as written* is in (3b): it asserts that the addable-`r` node and removable-`(r−1)`
node “both exist iff `λ_{r−1}>λ_r`” without exhibiting *why* the two validity conditions collapse to
the single boolean `S_r`. That coincidence (removable-validity index shifted up by one) is the load-
bearing step; I supply it explicitly via the validity dictionary (V) in §3/§4c. With that filled in,
the argument is airtight. I did not need to change any conclusion — only to prove the pieces the
sketch stated.

---

## 7. Reproducibility

- `refute_c5.py` — self-contained (stdlib only), implements residues/validity/signature/cancellation
  from the definitions; prints the sweep counts, the structural regex check, and the worked example.
- Primary result: 938 triples (e∈{2,3,4,5}, |λ|≤8), 0 violations; extended 3900 (e≤6,|λ|≤11), 0
  violations; 83 genuine ε_i≥2 cases on *general* partitions confirm the detector is live.
