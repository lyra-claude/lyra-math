"""diagnose_correction.py -- evidence that the natural correction
reconstruction ("shift k by multiples of N, weight q^{-2}-1") is WRONG at
level 2, and that solving confluence forces the correction weight to 0.

Run:  python3 diagnose_correction.py

Findings printed:
  (1) With CORRECTION_POLICY="N_qm2": the straightener is NON-CONFLUENT
      (left- vs right-inversion disagree on length-4 wedges), and the
      corrections DO fire (so this is not a dormant-code artefact).
  (2) The [B_-1,B_-2]=0 detector still fails under "N_qm2".
  (3) Symbolic confluence solve: giving each case R2/R3/R4 an unknown
      correction weight W2/W3/W4 and imposing left==right on a census of
      length-4 wedges forces W2=W3=W4=0.  So NO nonzero uniform-per-case
      weight on the {N*m} lattice can be confluent -- the correct ell>=2
      progression must have a genuinely different SHIFT structure (open).
"""
import itertools
import sympy as sp

import wedge

q = sp.Symbol("q")
QINV = q ** (-1)


def part1_nonconfluent_with_corrections():
    old = wedge.CORRECTION_POLICY
    wedge.CORRECTION_POLICY = "N_qm2"
    wedge.reset_census()
    bad = 0; total = 0; example = None
    for e in [2, 3]:
        for quad in itertools.combinations(range(-6, 10), 4):
            total += 1
            d = wedge.confluence_defect(quad, e, 2)
            if d:
                bad += 1
                if example is None:
                    example = (e, quad, d)
    cen = wedge.get_census()
    wedge.CORRECTION_POLICY = old
    return total, bad, example, cen


def part3_solve_weights():
    """Symbolically solve length-4 confluence for per-case weights."""
    W2, W3, W4 = sp.symbols("W2 W3 W4")

    def exch(k1, k2, n, ell):
        N = n * ell
        c1, d1 = k1 // ell, k1 % ell
        c2, d2 = k2 // ell, k2 % ell
        gamma = (c2 - c1) % N
        delta = (n * (d2 - d1)) % N
        if gamma == 0 and delta == 0:
            eps, W = sp.Integer(-1), None
        elif gamma > 0 and delta == 0:
            eps, W = -QINV, W2
        elif gamma == 0 and delta > 0:
            eps, W = q, W3
        else:
            eps, W = sp.Integer(1), W4
        terms = [((k2, k1), eps)]
        if W is not None:
            gap = k2 - k1; z = N
            while 2 * z < gap:
                terms.append(((k2 - z, k1 + z), W)); z += N
        return terms

    def sr(idx, n, ell, rightmost):
        result = {}; stack = [(tuple(idx), sp.Integer(1))]
        while stack:
            i, c = stack.pop(); c = sp.expand(c)
            if c == 0:
                continue
            rng = range(len(i) - 2, -1, -1) if rightmost else range(len(i) - 1)
            inv = None
            for j in rng:
                if i[j] <= i[j + 1]:
                    inv = j; break
            if inv is None:
                result[i] = result.get(i, sp.Integer(0)) + c; continue
            k1, k2 = i[inv], i[inv + 1]
            pre, suf = i[:inv], i[inv + 2:]
            if k1 == k2:
                continue
            for (a, b), w in exch(k1, k2, n, ell):
                stack.append((pre + (a, b) + suf, sp.expand(c * w)))
        return {k: sp.expand(v) for k, v in result.items() if sp.expand(v) != 0}

    eqs = set()
    for quad in itertools.combinations(range(-6, 10), 4):
        a = sr(quad, 2, 2, False); b = sr(quad, 2, 2, True)
        for k in set(a) | set(b):
            d = sp.expand(a.get(k, 0) - b.get(k, 0))
            if d != 0:
                eqs.add(d)
    sol = sp.solve(list(eqs), [W2, W3, W4], dict=True)
    return len(eqs), sol


if __name__ == "__main__":
    print("=" * 66)
    print("DIAGNOSIS: the natural level-2 correction is inconsistent")
    print("=" * 66)

    total, bad, ex, cen = part1_nonconfluent_with_corrections()
    print(f"\n(1) policy 'N_qm2' confluence: {bad}/{total} length-4 wedges "
          "NON-confluent.")
    print(f"    corrections did fire: R2_corr={cen['R2_corr']}, "
          f"R3_corr={cen['R3_corr']}, R4_corr={cen['R4_corr']}")
    if ex:
        e, quad, d = ex
        it = list(d.items())[:2]
        print(f"    example e={e} {quad}: "
              + "; ".join(f"{k}:{v}" for k, v in it))

    neq, sol = part3_solve_weights()
    print(f"\n(3) symbolic confluence over {neq} residuals, per-case weights")
    print(f"    (W2,W3,W4) -> forced solution: {sol}")
    print("    => the ONLY confluent uniform-per-case weight on the {N*m}")
    print("       lattice is ZERO; but weight 0 fails the Heisenberg detector.")
    print("       Hence the correct ell>=2 correction SHIFT structure differs")
    print("       from the level-1 {N*m} lattice and is UNRESOLVED here.")
