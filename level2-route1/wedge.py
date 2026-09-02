"""wedge.py -- level-ell Uglov q-wedge straightening (Prop 3.16 / Def 2.4).

INDEPENDENT level-2 re-implementation, built from the published Uglov spec
(the four-case exchange rule R1-R4 and the correction shift progressions),
NOT from anyone else's code.  Decorrelated from Clio's route3_uglov.py by
construction: none of her files were read.

=====================================================================
STATUS (read this first -- honest current state)
=====================================================================
  * The FOUR-CASE PREFACTOR rule (R1..R4 below) is implemented and is
    fully CONFLUENT on its own (verified: 0 non-confluent 4-wedges over a
    wide census).  It reduces EXACTLY to the verified level-1 route1 B_{-1}
    (0 mismatches, e in {2,3,4}).
  * The CORRECTION SHIFT PROGRESSION could NOT be determined without
    guessing.  The natural reconstruction ("shift k by multiples of N with
    the level-1 weight q^{-2}-1") is provably WRONG at level 2:
      - it is NON-CONFLUENT (leftmost- vs rightmost-inversion straightening
        disagree on length-4 wedges), and
      - solving the length-4 confluence equations symbolically for the
        per-case correction weight forces W2=W3=W4=0 (the ONLY confluent
        weight is zero).
    But W=0 (prefactor-only) FAILS the internal detector [B_-1,B_-2]=0 on
    every level-2 config, so corrections are genuinely required.
  * CONCLUSION: the exact correction progression at level ell>=2 is an
    OPEN gap in the spec I was given.  See CORRECTION_POLICY below and the
    report.  Do NOT trust the correction terms; the prefactor rule and the
    two detector instruments (confluence test + [B_-1,B_-2]) are solid.

=====================================================================
INDEX ENCODING  k  <->  (c, d)      [pinned by REACHABILITY]
=====================================================================
A wedge factor is a single integer k in ZZ.  Level ell, rank n = e,
aligned lattice N = n * ell.  Encoding A (the unique one making all four
rules R1..R4 reachable -- see encoding_reachability.py):

    content   c(k) = k // ell            (integer quotient)
    runner    d(k) = k mod ell   in {0,...,ell-1}

Rejected alternative c(k)=k: it makes gamma=0 imply k1==k2 (mod N) hence
same runner, so R3 (gamma=0, delta>0) becomes UNREACHABLE -- structurally
inconsistent with the rule set.

Consistency the encoding satisfies:
  * ell = 1 ==> N = n, d(k)=0 always, delta==0 always; only R1/R2 fire,
    both antisymmetric, reproducing the verified level-1 rule
    u_a ^ u_b = -q^{-1} u_b^u_a + (q^{-2}-1) Sum.  (0 mismatches vs route1.)
  * adjacent EQUAL k1==k2 -> gamma=delta=0 -> R1 (eps=-1) -> u_k^u_k = 0.

=====================================================================
THE EXCHANGE RULE (Uglov Prop 3.16)
=====================================================================
For an adjacent OUT-OF-ORDER pair u_{k1} ^ u_{k2} (k1 <= k2):

    gamma = (c2 - c1) mod N        (c_i = k_i // ell)
    delta = n*(d2 - d1) mod N       (d_i = k_i mod ell)

    u_{k1} ^ u_{k2} = eps * u_{k2} ^ u_{k1}
                      + Sum_{z>0} coeff_z * u_{k2 - z} ^ u_{k1 + z}

  PREFACTORS (fixed by spec, verified confluent standalone):
    (R1) gamma=0, delta=0  ->  eps = -1
    (R2) gamma>0, delta=0  ->  eps = -q^{-1}
    (R3) gamma=0, delta>0  ->  eps = +q
    (R4) gamma>0, delta>0  ->  eps = +1

  CORRECTIONS: see CORRECTION_POLICY.  The published "z in {gamma+Nm},
  {delta+Nm}, {gamma+delta+N(m-1)}, {Nm}" text is under-determined once
  lifted to encoding A (gamma/delta are c-unit residues while z shifts k);
  every reconstruction tried is non-confluent for nonzero weight.  Left
  OPEN and flagged; the default policy below is CORRECTIONS_OFF so the
  module ships a confluent (but Heisenberg-incomplete) straightener.
"""

import sympy as sp

q = sp.Symbol("q")
QINV = q ** (-1)
CORR = q ** (-2) - 1  # (q^{-2} - 1), the level-1 correction weight


def content(k, ell):
    """Content coordinate under encoding A: c = floor(k/ell)."""
    return k // ell


def runner(k, ell):
    """Runner coordinate under encoding A: d = k mod ell, in {0,...,ell-1}."""
    return k % ell


# -------------------------------------------------------------------------
# CORRECTION_POLICY -- the OPEN part of the spec.
#   "off"    : no correction terms (prefactor-only).  CONFLUENT, reduces to
#              level-1 route1 exactly, but FAILS the [B_-1,B_-2]=0 detector
#              (corrections are genuinely needed for the Heisenberg action).
#              This is the SAFE default: it never ships a non-confluent /
#              wrong-but-plausible answer.
#   "N_qm2"  : the natural (but PROVABLY WRONG) reconstruction -- shift k by
#              multiples of N with weight q^{-2}-1.  Non-confluent; kept only
#              so the negative diagnostics (search / confluence) can exhibit
#              it.  DO NOT use for real computation.
# The correct level>=2 correction progression is UNRESOLVED (see report).
CORRECTION_POLICY = "off"


def _eps_and_progressions(k1, k2, n, ell):
    """Return (eps, gamma, delta, bases, N) for adjacent out-of-order pair
    k1 <= k2, under encoding A."""
    N = n * ell
    gamma = (content(k2, ell) - content(k1, ell)) % N
    delta = (n * (runner(k2, ell) - runner(k1, ell))) % N

    if gamma == 0 and delta == 0:      # R1
        eps = sp.Integer(-1)
    elif gamma > 0 and delta == 0:     # R2
        eps = -QINV
    elif gamma == 0 and delta > 0:     # R3
        eps = q
    else:                              # R4  gamma>0, delta>0
        eps = sp.Integer(1)

    # correction shift lattice: multiples of N (level-1 faithful policy)
    bases = [N]
    return eps, gamma, delta, bases, N


def exchange(k1, k2, n, ell):
    """Rewrite an out-of-order adjacent pair (k1,k2) with k1<=k2.

    Returns a list of (new_pair_tuple, coeff) terms replacing u_{k1}^u_{k2}.
    Records which rule fired and whether any correction term survived, in the
    module-level SEEN census (see reset_census / get_census).
    """
    eps, gamma, delta, bases, N = _eps_and_progressions(k1, k2, n, ell)

    terms = []
    # swap term
    terms.append(((k2, k1), eps))

    # correction terms (only under the WRONG diagnostic policy "N_qm2";
    # default policy "off" ships no corrections -- see CORRECTION_POLICY).
    gap = k2 - k1
    corr_fired = False
    if CORRECTION_POLICY == "N_qm2":
        z = N
        while 2 * z < gap:
            terms.append(((k2 - z, k1 + z), CORR))
            corr_fired = True
            z += N

    _census_record(eps, gamma, delta, bases, corr_fired)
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
        coeff = sp.expand(coeff)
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
            result[idx] = result.get(idx, sp.Integer(0)) + coeff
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
            stack.append((new, sp.expand(coeff * w)))

    return {k: sp.expand(v) for k, v in result.items() if sp.expand(v) != 0}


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
        d = sp.expand(a.get(k, 0) - b.get(k, 0))
        if d != 0:
            out[k] = d
    return out
