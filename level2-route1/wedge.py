"""wedge.py -- level-ell Uglov q-wedge straightening (Prop 3.16 / p:RULES).

INDEPENDENT level-2 re-implementation, built from the published Uglov spec
(math/9905196, Prop. p:RULES -- the four-case exchange rule R1-R4 and the
exact correction shift progressions transcribed verbatim from the primary
source), NOT from anyone else's code.  Decorrelated from Clio's
route3_uglov.py by construction: none of her files were read.

=====================================================================
STATUS (read this first -- honest current state)
=====================================================================
  * The FOUR-CASE PREFACTOR rule (R1..R4 below) is implemented and is
    fully CONFLUENT.  It reduces EXACTLY to the verified level-1 route1
    B_{-1} (0 mismatches, e in {2,3,4}).
  * The CORRECTION SHIFT PROGRESSIONS are now implemented EXACTLY from
    Uglov math/9905196 Prop. p:RULES (CORRECTION_POLICY="uglov", the
    default).  Each progression's coefficient is an exact Laurent
    polynomial in q; the /(q+q^{-1}) divisions in R4 cancel exactly
    (verified by sympy.cancel).  Terms are generated while the displayed
    wedge is still strictly descending and dropped at the first m where it
    is not.
  * With the exact corrections ON, the internal detector [B_{-1},B_{-2}]=0
    passes over the full ell=2 census.  See verify_level2.py.

=====================================================================
INDEX DECOMPOSITION  k  <->  (c, d)      [Uglov's own, math/9905196]
=====================================================================
A wedge factor is a single integer k in ZZ.  Level ell, rank n = e,
aligned lattice N = n * ell.  Uglov writes each integer index k uniquely as

    k = c + n*(d - 1) - n*ell*mu,   c in {1,...,n}, d in {1,...,ell}, mu in ZZ.

Hence
    c(k) = ((k - 1) mod n) + 1                    in {1,...,n}
    d(k) = (((k - c(k)) // n) mod ell) + 1        in {1,...,ell}

This is the decomposition in which the coefficients of Prop. p:RULES are
stated (gamma, delta are read off c, d).  It makes all four rules reachable
(see encoding_reachability.py / the decomp reachability check).

Consistency the decomposition satisfies:
  * ell = 1 ==> N = n, d(k)=1 always, delta==0 always; only R1/R2 fire,
    reproducing the verified level-1 rule
    u_a ^ u_b = -q^{-1} u_b^u_a + (q^{-2}-1) Sum.  (0 mismatches vs route1.)
  * adjacent EQUAL k1==k2 -> gamma=delta=0 -> R1 (eps=-1) -> u_k^u_k = 0.

=====================================================================
THE EXCHANGE RULE (Uglov math/9905196, Prop. p:RULES)
=====================================================================
For an adjacent OUT-OF-ORDER pair u_{k1} ^ u_{k2} (k1 <= k2):

    gamma = (c2 - c1) mod N
    delta = n*(d2 - d1) mod N

    u_{k1} ^ u_{k2} = eps * u_{k2} ^ u_{k1}  +  Sum (correction terms)

  (R1) gamma=0, delta=0:  eps = -1, no corrections.

  (R2) gamma>0, delta=0:  eps = -q^{-1}, plus
    + (q^-2 - 1) Sum_{m>=0} q^{-2m}   u_{k2-gamma-N m} ^ u_{k1+gamma+N m}
    - (q^-2 - 1) Sum_{m>=1} q^{-2m+1} u_{k2-N m}       ^ u_{k1+N m}

  (R3) gamma=0, delta>0:  eps = +q, plus
    + (q^2 - 1) Sum_{m>=0} q^{2m}   u_{k2-delta-N m} ^ u_{k1+delta+N m}
    + (q^2 - 1) Sum_{m>=1} q^{2m-1} u_{k2-N m}       ^ u_{k1+N m}

  (R4) gamma>0, delta>0:  eps = +1, plus (all added with +):
    + (q-q^-1) Sum_{m>=0} (q^{2m+1}+q^{-2m-1})/(q+q^-1) u_{k2-delta-N m}^u_{k1+delta+N m}
    + (q-q^-1) Sum_{m>=0} (q^{2m+1}+q^{-2m-1})/(q+q^-1) u_{k2-gamma-N m}^u_{k1+gamma+N m}
    + (q-q^-1) Sum_{m>=1} (q^{2m}-q^{-2m})/(q+q^-1) u_{k2+N-gamma-delta-N m}^u_{k1-N+gamma+delta+N m}
    + (q-q^-1) Sum_{m>=1} (q^{2m}-q^{-2m})/(q+q^-1) u_{k2-N m}^u_{k1+N m}

TERMINATION (all sums): keep each generated term ONLY while its displayed
wedge u_left ^ u_right is strictly descending (left > right); drop the term
and STOP the progression at the first m where it is not.  The result is then
recursively straightened.
"""

import sympy as sp

q = sp.Symbol("q")
QINV = q ** (-1)
CORR = q ** (-2) - 1  # (q^{-2} - 1), the level-1 correction weight


def content(k, n):
    """Uglov content coordinate: c = ((k-1) mod n) + 1, in {1,...,n}."""
    return ((k - 1) % n) + 1


def runner(k, n, ell):
    """Uglov runner coordinate: d in {1,...,ell}, from k = c + n(d-1) - N*mu."""
    c = content(k, n)
    j = (k - c) // n            # exact: (k - c) is divisible by n
    return (j % ell) + 1


# -------------------------------------------------------------------------
# CORRECTION_POLICY
#   "uglov"  : the exact correction progressions from math/9905196
#              Prop. p:RULES (R2/R3/R4).  DEFAULT.  Passes [B_-1,B_-2]=0.
#   "off"    : no correction terms (prefactor-only).  CONFLUENT, reduces to
#              level-1 route1 exactly, but FAILS the [B_-1,B_-2]=0 detector.
#              Kept for the diagnostic that corrections are genuinely needed.
#   "N_qm2"  : the naive (WRONG) reconstruction -- shift k by multiples of N
#              with weight q^{-2}-1.  Kept only for negative diagnostics.
CORRECTION_POLICY = "uglov"


def _eps(gamma, delta):
    if gamma == 0 and delta == 0:      # R1
        return sp.Integer(-1)
    if gamma > 0 and delta == 0:       # R2
        return -QINV
    if gamma == 0 and delta > 0:       # R3
        return q
    return sp.Integer(1)               # R4


def _progression(k1, k2, left_shift, right_shift, m0, coeff_fn):
    """Generate correction terms for one Uglov progression.

    For m = m0, m0+1, ... the displayed wedge is
        u_{k2 - left_shift(m)} ^ u_{k1 + right_shift(m)}.
    Emit (pair, coeff_fn(m)) while that wedge is strictly descending
    (left > right); STOP at the first m where it is not.
    """
    out = []
    m = m0
    while True:
        left = k2 - left_shift(m)
        right = k1 + right_shift(m)
        if left <= right:              # no longer strictly descending -> stop
            break
        out.append(((left, right), sp.expand(coeff_fn(m))))
        m += 1
    return out


def _uglov_corrections(k1, k2, gamma, delta, N):
    """Exact correction terms (R2/R3/R4) per Uglov Prop. p:RULES."""
    terms = []

    if gamma > 0 and delta == 0:            # R2
        # + (q^-2 - 1) Sum_{m>=0} q^{-2m}  u_{k2-gamma-Nm} ^ u_{k1+gamma+Nm}
        terms += _progression(
            k1, k2,
            left_shift=lambda m: gamma + N * m,
            right_shift=lambda m: gamma + N * m,
            m0=0,
            coeff_fn=lambda m: (q ** (-2) - 1) * q ** (-2 * m))
        # - (q^-2 - 1) Sum_{m>=1} q^{-2m+1}  u_{k2-Nm} ^ u_{k1+Nm}
        terms += _progression(
            k1, k2,
            left_shift=lambda m: N * m,
            right_shift=lambda m: N * m,
            m0=1,
            coeff_fn=lambda m: -(q ** (-2) - 1) * q ** (-2 * m + 1))

    elif gamma == 0 and delta > 0:          # R3
        # + (q^2 - 1) Sum_{m>=0} q^{2m}  u_{k2-delta-Nm} ^ u_{k1+delta+Nm}
        terms += _progression(
            k1, k2,
            left_shift=lambda m: delta + N * m,
            right_shift=lambda m: delta + N * m,
            m0=0,
            coeff_fn=lambda m: (q ** 2 - 1) * q ** (2 * m))
        # + (q^2 - 1) Sum_{m>=1} q^{2m-1}  u_{k2-Nm} ^ u_{k1+Nm}
        terms += _progression(
            k1, k2,
            left_shift=lambda m: N * m,
            right_shift=lambda m: N * m,
            m0=1,
            coeff_fn=lambda m: (q ** 2 - 1) * q ** (2 * m - 1))

    elif gamma > 0 and delta > 0:           # R4
        pref = q - q ** (-1)
        denom = q + q ** (-1)
        cA = lambda m: pref * (q ** (2 * m + 1) + q ** (-2 * m - 1)) / denom
        cB = lambda m: pref * (q ** (2 * m) - q ** (-2 * m)) / denom
        # (a) delta progression, m>=0
        terms += _progression(
            k1, k2,
            left_shift=lambda m: delta + N * m,
            right_shift=lambda m: delta + N * m,
            m0=0, coeff_fn=cA)
        # (b) gamma progression, m>=0
        terms += _progression(
            k1, k2,
            left_shift=lambda m: gamma + N * m,
            right_shift=lambda m: gamma + N * m,
            m0=0, coeff_fn=cA)
        # (c) (gamma+delta - N) progression, m>=1
        terms += _progression(
            k1, k2,
            left_shift=lambda m: (gamma + delta - N) + N * m,
            right_shift=lambda m: (gamma + delta - N) + N * m,
            m0=1, coeff_fn=cB)
        # (d) N progression, m>=1
        terms += _progression(
            k1, k2,
            left_shift=lambda m: N * m,
            right_shift=lambda m: N * m,
            m0=1, coeff_fn=cB)

    return terms


def exchange(k1, k2, n, ell):
    """Rewrite an out-of-order adjacent pair (k1,k2) with k1<=k2.

    Returns a list of (new_pair_tuple, coeff) terms replacing u_{k1}^u_{k2}.
    Records which rule fired and whether any correction term survived, in the
    module-level SEEN census (see reset_census / get_census).
    """
    N = n * ell
    c1, c2 = content(k1, n), content(k2, n)
    d1, d2 = runner(k1, n, ell), runner(k2, n, ell)
    gamma = (c2 - c1) % N
    delta = (n * (d2 - d1)) % N
    eps = _eps(gamma, delta)

    terms = [((k2, k1), eps)]           # swap term
    corr_fired = False

    if CORRECTION_POLICY == "uglov":
        corr = _uglov_corrections(k1, k2, gamma, delta, N)
        # a term "fires" if it carries a nonzero coefficient (all do here)
        corr_fired = any(sp.expand(w) != 0 for _, w in corr)
        terms += corr
    elif CORRECTION_POLICY == "N_qm2":
        gap = k2 - k1
        z = N
        while 2 * z < gap:
            terms.append(((k2 - z, k1 + z), CORR))
            corr_fired = True
            z += N

    _census_record(eps, gamma, delta, None, corr_fired)
    return terms


# --------------------------------------------------------------------------
# Sensitivity census: which rules fire, and whether corrections are nonzero.
# --------------------------------------------------------------------------
_CENSUS = None


def reset_census():
    global _CENSUS
    _CENSUS = {
        "R1_eps": 0, "R2_eps": 0, "R3_eps": 0, "R4_eps": 0,
        "R2_corr": 0, "R3_corr": 0, "R4_corr": 0,
    }


def get_census():
    return dict(_CENSUS) if _CENSUS is not None else None


def _census_record(eps, gamma, delta, bases, corr_fired):
    if _CENSUS is None:
        return
    if gamma == 0 and delta == 0:
        _CENSUS["R1_eps"] += 1
    elif gamma > 0 and delta == 0:
        _CENSUS["R2_eps"] += 1
        if corr_fired:
            _CENSUS["R2_corr"] += 1
    elif gamma == 0 and delta > 0:
        _CENSUS["R3_eps"] += 1
        if corr_fired:
            _CENSUS["R3_corr"] += 1
    else:
        _CENSUS["R4_eps"] += 1
        if corr_fired:
            _CENSUS["R4_corr"] += 1


# --------------------------------------------------------------------------
# Straightening a full wedge state.
# --------------------------------------------------------------------------
def straighten(state, n, ell, naive_bug=False, pick="left"):
    """Fully straighten a wedge state {tuple(indices) -> coeff} to the
    strictly-descending basis.

    naive_bug=True activates the NEGATIVE CONTROL: it zeroes ANY wedge that
    contains a repeated index ANYWHERE (the buggy anywhere-repeat shortcut),
    instead of only killing an adjacent-equal pair via R1.  The correct
    implementation (naive_bug=False) never does this.

    pick in {"left","right"} chooses which adjacent inversion to reduce
    first.  A confluent rule gives the SAME result for both; the confluence
    instrument (confluence_defect) exploits this.
    """
    result = {}
    stack = list(state.items())

    while stack:
        idx, coeff = stack.pop()
        # cancel (not expand): R4 coefficients carry exact /(q+q^-1) divisions
        # that only collapse to Laurent polynomials under cancellation.
        coeff = sp.cancel(coeff)
        if coeff == 0:
            continue

        if naive_bug:
            # THE BUG: kill any wedge with a repeated index anywhere.
            if len(set(idx)) < len(idx):
                continue

        # find an adjacent non-descending pair: idx[i] <= idx[i+1]
        rng = (range(len(idx) - 1) if pick == "left"
               else range(len(idx) - 2, -1, -1))
        inv = None
        for i in rng:
            if idx[i] <= idx[i + 1]:
                inv = i
                break
        if inv is None:
            result[idx] = sp.cancel(result.get(idx, sp.Integer(0)) + coeff)
            continue

        k1 = idx[inv]
        k2 = idx[inv + 1]
        prefix = idx[:inv]
        suffix = idx[inv + 2:]

        # Adjacent EQUAL entries: handled by the rule (R1 gives eps=-1, so
        # u_k ^ u_k = -u_k ^ u_k => = 0).  We short-circuit that here to avoid
        # spinning, but ONLY for genuinely adjacent equal indices.
        if k1 == k2:
            continue  # u_k ^ u_k = 0 (adjacent equal only)

        for (a, b), w in exchange(k1, k2, n, ell):
            new = prefix + (a, b) + suffix
            stack.append((new, sp.cancel(coeff * w)))

    return {k: sp.cancel(v) for k, v in result.items() if sp.cancel(v) != 0}


# --------------------------------------------------------------------------
# Confluence instrument (convention-independent internal sanity check).
# A correct exchange rule is a confluent rewriting system: reducing the
# leftmost vs the rightmost adjacent inversion first must give the same
# straightened result.  Any disagreement proves the rule is inconsistent.
# --------------------------------------------------------------------------
def confluence_defect(idx, n, ell):
    """Return {basis -> nonzero (left-right) coeff difference} for a single
    input wedge tuple idx.  Empty dict == confluent on this input."""
    a = straighten({tuple(idx): sp.Integer(1)}, n, ell, pick="left")
    b = straighten({tuple(idx): sp.Integer(1)}, n, ell, pick="right")
    out = {}
    for k in set(a) | set(b):
        d = sp.cancel(a.get(k, 0) - b.get(k, 0))
        if d != 0:
            out[k] = d
    return out
