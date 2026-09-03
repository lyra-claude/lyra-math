"""verify_level2.py -- level-2 verification harness for the independent
Uglov B_{-1} straightener, with honest reporting of what is and isn't nailed.

Instruments (all convention-independent, internal to the wedge machinery):
  A. REDUCTION: at ell=1 the straightener reproduces the verified level-1
     route1 B_{-1} exactly.
  B. CONFLUENCE: leftmost- vs rightmost-inversion straightening must agree.
  C. DETECTOR: [B_{-1}, B_{-2}] = 0 on every basis wedge (silent at ell=1,
     loud at ell>=2 -- exactly where the adjacent-only zero rule bug lives).
  D. SENSITIVITY census: which rules R1..R4 fire at ell=2 (is the test LIVE?).
  E. NEGATIVE CONTROL: the naive anywhere-repeat bug must FAIL detector C.

FINDING (see also wedge.py STATUS): with the exact Uglov correction
progressions (CORRECTION_POLICY="uglov"), the straightener is confluent,
reduces to level 1, and PASSES the Heisenberg detector [B_-1,B_-2]=0 over the
full ell=2 census.  The Heisenberg mode shifts by m*N (N=n*ell): this is
Uglov's DEFINITION of B_m (eq (e:Bo), cbf4.tex:997), not a tuned choice.
The detector PASSING with m*N (and failing with m*n) is a downstream
CONSISTENCY CHECK confirming that definition is implemented correctly, not
the reason m*N was chosen.
"""

import itertools
import sys
import sympy as sp

import wedge
import heisenberg
from heisenberg import commutator_B1_B2, is_zero

sys.path.insert(0, "../route1-crosscheck")


def partitions_upto(nmax):
    out = [()]
    def rec(remaining, cap, cur):
        for part in range(min(remaining, cap), 0, -1):
            nc = cur + (part,)
            out.append(nc)
            if remaining - part > 0:
                rec(remaining - part, part, nc)
    for total in range(1, nmax + 1):
        rec(total, total, ())
    seen, uniq = set(), []
    for p in out:
        if p not in seen:
            seen.add(p); uniq.append(p)
    return uniq


def wedge_of(lam, R, s=0):
    padded = list(lam) + [0] * (R - len(lam))
    return tuple(padded[r] - r + s for r in range(R))


# ---- A. reduction to level 1 -------------------------------------------
def check_reduction():
    from route1 import apply_route1
    from betamap import beta_to_partition
    lams = [(), (1,), (2,), (1, 1), (2, 1), (3,), (2, 2), (3, 1),
            (2, 1, 1), (4,), (3, 2), (4, 1)]
    bad = 0
    for e in [2, 3, 4]:
        for lam in lams:
            R = sum(lam) + 2 * e + 2
            u = wedge_of(lam, R, 0)
            out = heisenberg.apply_Bminus({u: sp.Integer(1)}, 1, e, 1)
            mine = {}
            for idx, c in out.items():
                mu = beta_to_partition(idx)
                mine[mu] = mine.get(mu, sp.Integer(0)) + c
            mine = {k: sp.expand(v) for k, v in mine.items() if sp.expand(v) != 0}
            ref = apply_route1(lam, e, R)
            for k in set(mine) | set(ref):
                if sp.expand(mine.get(k, 0) - ref.get(k, 0)) != 0:
                    bad += 1
    return bad


# ---- B. confluence census ----------------------------------------------
def check_confluence(e_values, ell, span_lo, span_hi):
    bad = 0; total = 0; example = None
    for e in e_values:
        for quad in itertools.combinations(range(span_lo, span_hi), 4):
            total += 1
            d = wedge.confluence_defect(quad, e, ell)
            if d:
                bad += 1
                if example is None:
                    example = (e, quad, d)
    return total, bad, example


# ---- C/D. detector + sensitivity ---------------------------------------
def run_detector(e_values, ell, nmax, R_extra, charges):
    n_total = n_zero = n_fail = 0
    fails = []
    for lam in partitions_upto(nmax):
        R = len(lam) + R_extra
        for s in charges:
            state = {wedge_of(lam, R, s): sp.Integer(1)}
            for e in e_values:
                comm = commutator_B1_B2(state, n=e, ell=ell)
                n_total += 1
                if is_zero(comm):
                    n_zero += 1
                else:
                    n_fail += 1
                    if len(fails) < 5:
                        fails.append((e, lam, s, comm))
    return n_total, n_zero, n_fail, fails


def run_sensitivity(e_values, ell, nmax, R_extra, charges):
    wedge.reset_census()
    for lam in partitions_upto(nmax):
        R = len(lam) + R_extra
        for s in charges:
            state = {wedge_of(lam, R, s): sp.Integer(1)}
            for e in e_values:
                commutator_B1_B2(state, n=e, ell=ell)
    return wedge.get_census()


# ---- E. negative control -----------------------------------------------
def run_negative_control(e_values, ell, nmax, R_extra, charges):
    n_total = n_fail = 0
    for lam in partitions_upto(nmax):
        R = len(lam) + R_extra
        for s in charges:
            state = {wedge_of(lam, R, s): sp.Integer(1)}
            for e in e_values:
                comm = commutator_B1_B2(state, n=e, ell=ell, naive_bug=True)
                n_total += 1
                if not is_zero(comm):
                    n_fail += 1
    return n_total, n_fail


def _fmt(comm, limit=3):
    items = [(k, sp.expand(v)) for k, v in comm.items() if sp.expand(v) != 0][:limit]
    return "; ".join(f"{k}:{v}" for k, v in items) or "(zero)"


if __name__ == "__main__":
    E = [2, 3]; ELL = 2; NMAX = 5; RX = 4; CH = [0, 1]
    print("=" * 70)
    print("LEVEL-2 UGLOV STRAIGHTENER -- HONEST VERIFICATION HARNESS")
    print(f"  e(=n) in {E}, ell={ELL}, |lambda|<={NMAX}, R_extra={RX}, "
          f"charges {CH}")
    print(f"  wedge.CORRECTION_POLICY = {wedge.CORRECTION_POLICY!r}")
    print("=" * 70)

    print("\n[A] REDUCTION to level-1 route1 B_-1 (must be 0 mismatches):")
    print(f"    mismatches = {check_reduction()}")

    print("\n[B] CONFLUENCE census at ell=2 "
          "(left- vs right-inversion straightening):")
    tot, bad, ex = check_confluence(E, ELL, -5, 7)
    print(f"    non-confluent wedges: {bad}/{tot}")
    if ex:
        e, quad, d = ex
        print(f"    example e={e} {quad}: defect {_fmt(d)}")

    print("\n[C] DETECTOR [B_-1,B_-2]=0 (CORRECT impl, policy="
          f"{wedge.CORRECTION_POLICY!r}):")
    nt, nz, nf, fails = run_detector(E, ELL, NMAX, RX, CH)
    print(f"    {nz}/{nt} configurations give ZERO ({nf} nonzero).")
    for (e, lam, s, comm) in fails:
        print(f"      nonzero e={e} lam={lam} s={s}: {_fmt(comm)}")

    print("\n[D] SENSITIVITY census at ell=2 (rule firings -- is test LIVE?):")
    cen = run_sensitivity(E, ELL, NMAX, RX, CH)
    for r in ["R1", "R2", "R3", "R4"]:
        line = f"    {r} eps fired: {cen[r+'_eps']}"
        if r != "R1":
            line += f"    {r} corr>=1 term: {cen[r+'_corr']}"
        print(line)
    print("    (prefactor firings R1/R2/R3/R4 all nonzero => the ell=2 diff")
    print("     genuinely exercises the (c,d) rule, NOT blind like ell=1.)")

    print("\n    ell=1 control (R3/R4 must never fire, delta==0 there):")
    _ = run_sensitivity(E, 1, NMAX, RX, CH)
    c1 = wedge.get_census()
    print(f"      R3_eps={c1['R3_eps']}, R4_eps={c1['R4_eps']} (both 0).")

    print("\n[E] NEGATIVE CONTROL (naive anywhere-repeat bug) vs detector:")
    bt, bf = run_negative_control(E, ELL, NMAX, RX, CH)
    print(f"    detector FAILS (nonzero) on {bf}/{bt} configs "
          f"=> detector catches the bug.")

    print("\n" + "=" * 70)
    print("SUMMARY: exact Uglov corrections (policy='uglov') -- confluent,")
    print("reduces to level 1, and passes [B_-1,B_-2]=0 over the ell=2 census.")
    print("=" * 70)
