"""heisenberg.py -- Uglov Heisenberg mode operators B_{-m} on the level-ell
q-wedge, and the [B_{-1}, B_{-2}] = 0 detector.

B_{-m} acts on a wedge (ordered product u_{k_1} ^ ... ^ u_{k_R}) by shifting
each bead up by m*N in the aligned lattice (N = n*ell), summed over bead
positions:

    B_{-m}( u_{k_1} ^ ... ^ u_{k_R} )
        = Sum_{r=1}^{R}  u_{k_1} ^ ... ^ u_{k_r + m*N} ^ ... ^ u_{k_R}

then STRAIGHTEN back to the descending basis via wedge.straighten.  At ell=1,
N = n, so this reduces to the verified level-1 action (m=1 shifts by +e=+n).
At ell>=2 the mode shifts by a full aligned period m*N = m*n*ell, NOT m*n.
The m*N normalization is Uglov's DEFINITION of the mode operator B_m (eq
(e:Bo), cbf4.tex:997) -- not a tuned choice. That [B_-1,B_-2]=0 passes with
m*N and fails with m*n is a downstream CONSISTENCY CHECK confirming this
definition is implemented correctly, not the reason m*N was chosen.

DETECTOR.  Since [B_m, B_{m'}] = 0 unless m + m' = 0, and here
(-1)+(-2) = -3 != 0, we must have

    [B_{-1}, B_{-2}] |u> = B_{-1}(B_{-2}(u)) - B_{-2}(B_{-1}(u)) = 0

for every basis wedge u.  This is purely internal to the wedge/Heisenberg
machinery -- no multipartition dictionary, no Chevalley action.  It is
SILENT at ell=1 (all deltas vanish, rules degenerate) and LOUD at ell>=2.
"""

import sympy as sp

import wedge


def apply_Bminus(state, m, n, ell, naive_bug=False):
    """Apply B_{-m} to a straightened wedge state {tuple -> coeff}.

    Each factor is shifted up by m*N (N = n*ell); the resulting (generally
    out-of-order) wedges are straightened back to the descending basis.
    """
    shift = m * n * ell
    shifted = {}
    for idx, coeff in state.items():
        for r in range(len(idx)):
            new = list(idx)
            new[r] = new[r] + shift
            key = tuple(new)
            shifted[key] = shifted.get(key, sp.Integer(0)) + coeff
    return wedge.straighten(shifted, n, ell, naive_bug=naive_bug)


def _add(a, b):
    """a - already a dict; return a + b (both {tuple->coeff})."""
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, sp.Integer(0)) + v
    return {k: sp.cancel(v) for k, v in out.items() if sp.cancel(v) != 0}


def _sub(a, b):
    return _add(a, {k: -v for k, v in b.items()})


def commutator_B1_B2(basis_state, n, ell, naive_bug=False):
    """Return the dict {tuple -> coeff} for [B_{-1}, B_{-2}] applied to a
    single basis wedge, as B_{-1}B_{-2} - B_{-2}B_{-1}.

    basis_state: {tuple(indices): 1} single strictly-descending wedge.
    """
    b2 = apply_Bminus(basis_state, 2, n, ell, naive_bug=naive_bug)
    b1b2 = apply_Bminus(b2, 1, n, ell, naive_bug=naive_bug)

    b1 = apply_Bminus(basis_state, 1, n, ell, naive_bug=naive_bug)
    b2b1 = apply_Bminus(b1, 2, n, ell, naive_bug=naive_bug)

    return _sub(b1b2, b2b1)


def is_zero(state):
    return all(sp.cancel(v) == 0 for v in state.values())
