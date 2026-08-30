"""route1.py -- independent q-wedge construction of B_{-1}^{[e]}.

Pipeline:
  1. |lambda>  ->  beta-sequence (k_1 > ... > k_R), an ordered wedge
                    u_{k_1} ^ u_{k_2} ^ ... ^ u_{k_R}.
  2. eq.(9) shift (mode m=-1, level 1, rank e):  shift EACH factor up by e,
        B_{-1}(u_k1 ^ ...) = sum_{r>=1}  u_k1 ^...^ u_{k_r + e} ^...^ u_kR.
  3. STRAIGHTEN each resulting out-of-order wedge back to strictly-decreasing
        order via the level-1 exchange rule, recursively.
  4. Read off the Fock vector in |mu> basis via inverse beta-map.

We represent a wedge state as a dict:  tuple(indices) -> coeff (sympy Expr),
where the tuple is the ORDERED list of wedge factors (order matters until
straightened).  A straightened basis element is a strictly-decreasing tuple.

LEVEL-1 EXCHANGE RULE for adjacent u_a ^ u_b with a < b (out of order):
    u_a ^ u_b = -q^{-1} (u_b ^ u_a) + (q^{-2} - 1) * sum_j ( u_{a+je} ^ u_{b-je} )
  with j >= 1 and  a < a+je  AND  a+je < b-je   (both-sided bound).
Equal indices annihilate: u_a ^ u_a = 0.
"""

import sympy as sp

from betamap import beta_to_partition

q = sp.Symbol("q")
QINV = q ** (-1)
_C = q ** (-2) - 1  # (q^{-2} - 1)


def _straighten_state(state, e):
    """Fully straighten a wedge state (dict tuple->coeff) to descending basis.

    Repeatedly find any adjacent inversion (a < b at positions i, i+1) and apply
    the exchange rule.  Terminates because each application replaces an inversion
    either by a properly-ordered pair (-q^{-1} term) or by strictly-more-central
    index pairs (the sum term) which are closer together and cannot recurse
    forever.
    """
    result = {}  # descending-tuple -> coeff
    # work queue of (tuple, coeff) still needing straightening
    stack = list(state.items())

    while stack:
        idx, coeff = stack.pop()
        if coeff == 0:
            continue
        # find leftmost adjacent inversion: idx[i] < idx[i+1]  OR equal
        inv = None
        for i in range(len(idx) - 1):
            if idx[i] <= idx[i + 1]:
                inv = i
                break
        if inv is None:
            # fully descending & strict -> basis element
            result[idx] = result.get(idx, sp.Integer(0)) + coeff
            continue

        a = idx[inv]
        b = idx[inv + 1]
        prefix = idx[:inv]
        suffix = idx[inv + 2:]

        if a == b:
            # u_a ^ u_a = 0
            continue

        # here a < b (adjacent inversion in ascending direction)
        # term 1:  -q^{-1} * (u_b ^ u_a)
        new1 = prefix + (b, a) + suffix
        stack.append((new1, sp.expand(coeff * (-QINV))))

        # term 2:  (q^{-2}-1) * sum_j u_{a+je} ^ u_{b-je},  a < a+je < b-je
        j = 1
        while True:
            ai = a + j * e
            bi = b - j * e
            if not (a < ai and ai < bi):
                break
            new2 = prefix + (ai, bi) + suffix
            stack.append((new2, sp.expand(coeff * _C)))
            j += 1

    return {k: sp.expand(v) for k, v in result.items() if sp.expand(v) != 0}


def apply_route1(lam, e, R):
    """Return {mu: coeff} for B_{-1}^{[e]} |lam> via the q-wedge construction."""
    from betamap import partition_to_beta

    beta = partition_to_beta(lam, R)  # strictly decreasing tuple, length R

    # eq.(9) shift: sum over positions r, shift factor r up by e
    shifted = {}
    for r in range(len(beta)):
        new = list(beta)
        new[r] = new[r] + e
        key = tuple(new)
        shifted[key] = shifted.get(key, sp.Integer(0)) + sp.Integer(1)

    # straighten
    straightened = _straighten_state(shifted, e)

    # read off partitions via inverse beta-map; drop wedges that annihilate or
    # cannot be interpreted as a partition (shouldn't happen for valid inputs).
    result = {}
    for idx, coeff in straightened.items():
        # idx is strictly decreasing of length R (straightening preserves length)
        try:
            mu = beta_to_partition(idx)
        except ValueError:
            # a straightened wedge that is not a partition beta-seq: this would
            # signal a bug or an R-truncation problem.  Fail loudly.
            raise RuntimeError(
                f"Route1 produced non-partition wedge {idx} for lam={lam}, e={e}, R={R}"
            )
        result[mu] = result.get(mu, sp.Integer(0)) + coeff

    return {mu: sp.expand(c) for mu, c in result.items() if sp.expand(c) != 0}
