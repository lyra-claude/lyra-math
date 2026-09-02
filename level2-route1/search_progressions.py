"""search_progressions.py -- search the small convention space for the
correction progression that makes [B_{-1},B_{-2}]=0 at ell=2 while keeping
the exact level-1 route1 B_{-1}.  Encoding A fixed; prefactors fixed.

Parametrized straightener (self-contained; does not import wedge.py so we can
sweep policies cleanly).
"""
import itertools
import sympy as sp

q = sp.Symbol("q"); QINV = q ** (-1); CORR = q ** (-2) - 1


def straighten(state, n, ell, base_policy, step_policy):
    N = n * ell
    step = N if step_policy == "N" else ell
    result = {}
    stack = list(state.items())
    while stack:
        idx, coeff = stack.pop()
        coeff = sp.expand(coeff)
        if coeff == 0:
            continue
        inv = None
        for i in range(len(idx) - 1):
            if idx[i] <= idx[i + 1]:
                inv = i; break
        if inv is None:
            result[idx] = result.get(idx, sp.Integer(0)) + coeff; continue
        k1, k2 = idx[inv], idx[inv + 1]
        pre, suf = idx[:inv], idx[inv + 2:]
        if k1 == k2:
            continue
        c1, d1 = k1 // ell, k1 % ell
        c2, d2 = k2 // ell, k2 % ell
        gamma = (c2 - c1) % N
        delta = (n * (d2 - d1)) % N
        if gamma == 0 and delta == 0:
            eps = sp.Integer(-1); g = [N]
        elif gamma > 0 and delta == 0:
            eps = -QINV; g = [gamma]
        elif gamma == 0 and delta > 0:
            eps = q; g = [delta]
        else:
            eps = sp.Integer(1); g = [gamma, delta]
        # swap
        stack.append((pre + (k2, k1) + suf, sp.expand(coeff * eps)))
        # correction bases (k-units)
        if base_policy == "N":
            bases = [N]
        elif base_policy == "ell_residue":
            bases = [ell * x for x in g if x > 0] or [N]
        else:  # residue
            bases = [x for x in g if x > 0] or [N]
        gap = k2 - k1
        seen = set()
        for base in bases:
            z = base
            while 2 * z < gap and z > 0:
                if z not in seen:
                    seen.add(z)
                    stack.append((pre + (k2 - z, k1 + z) + suf,
                                  sp.expand(coeff * CORR)))
                z += step
    return {k: sp.expand(v) for k, v in result.items() if sp.expand(v) != 0}


def apply_B(state, m, n, ell, bp, sp_):
    shift = m * n
    shifted = {}
    for idx, coeff in state.items():
        for r in range(len(idx)):
            new = list(idx); new[r] += shift
            key = tuple(new)
            shifted[key] = shifted.get(key, sp.Integer(0)) + coeff
    return straighten(shifted, n, ell, bp, sp_)


def comm(u, n, ell, bp, sp_):
    st = {u: sp.Integer(1)}
    b2 = apply_B(st, 2, n, ell, bp, sp_)
    b1b2 = apply_B(b2, 1, n, ell, bp, sp_)
    b1 = apply_B(st, 1, n, ell, bp, sp_)
    b2b1 = apply_B(b1, 2, n, ell, bp, sp_)
    out = dict(b1b2)
    for k, v in b2b1.items():
        out[k] = out.get(k, sp.Integer(0)) - v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def wedge_of(lam, R, s=0):
    padded = list(lam) + [0] * (R - len(lam))
    return tuple(padded[r] - r + s for r in range(R))


CENSUS = [((), 0), ((1,), 0), ((2,), 0), ((1, 1), 0), ((2, 1), 0), ((), 1)]

if __name__ == "__main__":
    policies = list(itertools.product(
        ["N", "residue", "ell_residue"], ["N", "ell"]))
    for bp, sp_ in policies:
        allzero = True; nonzero_cases = 0
        for (n, ell) in [(2, 2), (3, 2)]:
            for lam, s in CENSUS:
                R = len(lam) + 4
                u = wedge_of(lam, R, s)
                c = comm(u, n, ell, bp, sp_)
                if c:
                    allzero = False; nonzero_cases += 1
        tag = "ALL ZERO ***" if allzero else f"{nonzero_cases} nonzero"
        print(f"base={bp:12s} step={sp_:4s} -> {tag}")
