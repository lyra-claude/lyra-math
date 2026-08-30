"""verify.py -- cross-check Route 1 (q-wedge) vs Route 2 (closed form).

For e in {2,3,4} and every partition lambda with |lambda| <= 8:
  - compute Route 1 and Route 2 vectors,
  - assert identical as Z[q,q^{-1}] coefficient vectors.

Also:
  - validate Route 2's abacus rule against a cell-based enumeration,
  - q=1 specialization sanity check,
  - R-stability check.
"""

import sys
import sympy as sp

from partitions import partitions_upto, partitions_of
from route1 import apply_route1
from route2 import apply_route2
from route2_cells import apply_route2_cells

q = sp.Symbol("q")


def R_for(lam, e):
    return sum(lam) + 2 * e + 2


def vectors_equal(v1, v2):
    """Compare two {mu: coeff} dicts as coefficient vectors over Z[q,q^{-1}]."""
    keys = set(v1) | set(v2)
    diffs = []
    for k in keys:
        c1 = v1.get(k, sp.Integer(0))
        c2 = v2.get(k, sp.Integer(0))
        d = sp.simplify(sp.expand(c1 - c2))
        if d != 0:
            diffs.append((k, sp.expand(c1), sp.expand(c2)))
    return (len(diffs) == 0), diffs


def specialize_q1(vec):
    return {k: sp.expand(c.subs(q, 1)) for k, c in vec.items()}


def main():
    es = [2, 3, 4]
    NMAX = 8

    total = 0
    passed = 0
    failures = []

    # Also validate the answer key's ribbon enumeration two ways (abacus vs cells)
    ribbon_mismatches = []

    per_e = {e: {"total": 0, "pass": 0} for e in es}

    for e in es:
        for lam in partitions_upto(NMAX):
            R = R_for(lam, e)
            v1 = apply_route1(lam, e, R)
            v2 = apply_route2(lam, e, R)

            # cross-check the answer key itself (abacus vs cell enumeration)
            v2c = apply_route2_cells(lam, e)
            ok_key, key_diffs = vectors_equal(v2, v2c)
            if not ok_key:
                ribbon_mismatches.append((e, lam, key_diffs))

            total += 1
            per_e[e]["total"] += 1
            ok, diffs = vectors_equal(v1, v2)
            if ok:
                passed += 1
                per_e[e]["pass"] += 1
            else:
                failures.append((e, lam, R, diffs, v1, v2))

    print("=" * 70)
    print("ROUTE 1 (q-wedge) vs ROUTE 2 (closed form) cross-check")
    print("=" * 70)
    for e in es:
        print(f"  e={e}: {per_e[e]['pass']}/{per_e[e]['total']} pass")
    print(f"  TOTAL: {passed}/{total} pass")
    print()

    if failures:
        print(f"!!! {len(failures)} FAILURES:")
        for (e, lam, R, diffs, v1, v2) in failures[:20]:
            print(f"  e={e}, lam={lam}, R={R}")
            for (mu, c1, c2) in diffs:
                print(f"      mu={mu}: route1={c1}   route2={c2}")
    else:
        print("  All Route1 == Route2.  No mismatches.")
    print()

    # answer-key internal cross-check
    print("-" * 70)
    print("Answer-key internal check: Route2 abacus vs cell-based ribbons")
    if ribbon_mismatches:
        print(f"!!! {len(ribbon_mismatches)} ribbon enumeration mismatches:")
        for (e, lam, diffs) in ribbon_mismatches[:20]:
            print(f"  e={e}, lam={lam}")
            for (mu, c1, c2) in diffs:
                print(f"      mu={mu}: abacus={c1}   cells={c2}")
    else:
        print("  abacus == cells for all cases.")
    print()

    # q=1 sanity check on a sample
    print("-" * 70)
    print("q=1 specialization check (both routes collapse to classical ribbon op)")
    q1_total = 0
    q1_pass = 0
    q1_fail = []
    for e in es:
        for lam in partitions_upto(NMAX):
            R = R_for(lam, e)
            v1 = specialize_q1(apply_route1(lam, e, R))
            v2 = specialize_q1(apply_route2(lam, e, R))
            v1 = {k: c for k, c in v1.items() if c != 0}
            v2 = {k: c for k, c in v2.items() if c != 0}
            q1_total += 1
            ok, diffs = vectors_equal(v1, v2)
            # also confirm integer coefficients
            allint = all(c.is_integer for c in v1.values()) and \
                     all(c.is_integer for c in v2.values())
            if ok and allint:
                q1_pass += 1
            else:
                q1_fail.append((e, lam, diffs, allint))
    print(f"  {q1_pass}/{q1_total} pass (equal AND integer coeffs at q=1)")
    if q1_fail:
        for (e, lam, diffs, allint) in q1_fail[:10]:
            print(f"  e={e}, lam={lam}, integer={allint}, diffs={diffs}")
    print()

    # R-stability check
    print("-" * 70)
    print("R-stability check (larger R must give identical results)")
    sample = [(2, (3, 1)), (3, (2, 2, 1)), (4, (4, 2)), (3, (5, 3)), (2, ()), (4, (1, 1, 1, 1))]
    stab_ok = True
    for (e, lam) in sample:
        R = R_for(lam, e)
        Rbig = R + 5
        vsmall = apply_route1(lam, e, R)
        vbig = apply_route1(lam, e, Rbig)
        ok, diffs = vectors_equal(vsmall, vbig)
        status = "OK" if ok else "MISMATCH"
        if not ok:
            stab_ok = False
        print(f"  e={e}, lam={lam}: R={R} vs R={Rbig}  -> {status}")
        if not ok:
            for (mu, c1, c2) in diffs:
                print(f"      mu={mu}: R{R}={c1}   R{Rbig}={c2}")
    print()

    print("=" * 70)
    overall = (not failures) and (not ribbon_mismatches) and \
              (q1_pass == q1_total) and stab_ok
    print("OVERALL:", "ALL CHECKS PASS" if overall else "SOME CHECKS FAILED")
    print("=" * 70)

    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
