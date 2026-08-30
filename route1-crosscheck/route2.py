"""route2.py -- closed-form ribbon operator (the answer key, Definition 3.4).

    B_{-1}^{[e]} |lambda>  =  sum_{mu = lambda + one e-ribbon}  (-q^{-1})^{h(mu/lambda)} |mu>

An e-ribbon (border strip / rim hook) of size e added to lambda giving a valid
partition mu.  We enumerate these via the ABACUS (beta-set) description, which
is the standard bijection:

  Adding an e-ribbon to lambda  <=>  taking one bead at beta-position k in the
  beta-set B(lambda) and moving it to position k+e, PROVIDED position k+e is
  empty (not in B).  The resulting beta-set is again a valid beta-sequence.

  The ribbon HEIGHT equals the number of beads of B strictly between k and k+e,
  i.e.  h = #{ j in B : k < j < k+e }.
  (This is the classic "height = one less than number of rows spanned"; the
  number of beads jumped over equals rows-spanned-minus-one.)

We verify this abacus rule independently against a direct cell-based ribbon
enumeration in route2_cells.py (used only as a sanity cross-check within
Route 2, not as the primary path).

Weight is (-q^{-1})^h.  NOT (-q)^h.
"""

import sympy as sp

from betamap import partition_to_beta, beta_to_partition

q = sp.Symbol("q")


def apply_route2(lam, e, R):
    """Return {mu (tuple): coeff (sympy Expr)} for B_{-1}^{[e]} |lam>.

    lam: partition tuple; e: rank; R: truncation length.
    """
    beta = partition_to_beta(lam, R)
    beta_set = set(beta)
    result = {}

    for k in beta:
        knew = k + e
        if knew in beta_set:
            continue  # target occupied -> not an addable ribbon via this bead
        # height = beads strictly between k and k+e
        h = sum(1 for j in beta_set if k < j < knew)
        # new beta-sequence: replace k by knew, resort descending
        new_beta = sorted((beta_set - {k}) | {knew}, reverse=True)
        mu = beta_to_partition(new_beta)
        coeff = (-q ** (-1)) ** h
        result[mu] = result.get(mu, sp.Integer(0)) + coeff

    # drop any zero coefficients
    return {mu: sp.expand(c) for mu, c in result.items() if sp.expand(c) != 0}
