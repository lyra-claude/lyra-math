"""route2_cells.py -- direct cell-based e-ribbon enumeration.

Independent-of-abacus enumeration of e-ribbons, used to validate the abacus
rule in route2.py.  A skew shape mu/lambda is an e-ribbon (border strip) iff:
  - |mu| = |lambda| + e,
  - lambda subset mu (mu_i >= lambda_i for all i, mu a valid partition),
  - the skew cells form a connected edgewise path with no 2x2 block.

We brute-force over candidate mu by trying to append a connected border strip.
Rather than search all mu, we directly build border strips: a border strip of
lambda is a connected sequence of "addable rim" cells.  We enumerate them via
the standard content-diagonal walk on the outer rim.

Height h = (#rows spanned by the ribbon) - 1.

This module is deliberately written in a completely different style from the
abacus code so the two agree only if both are correct.
"""

import sympy as sp

q = sp.Symbol("q")


def _cells(lam):
    """Set of (r, c) cells of the partition lam, 0-indexed."""
    return {(r, c) for r, part in enumerate(lam) for c in range(part)}


def _is_partition_cells(cells):
    """Check a set of cells forms a Young diagram (left-justified, top-justified)."""
    if not cells:
        return True
    rows = {}
    for (r, c) in cells:
        rows.setdefault(r, set()).add(c)
    maxr = max(rows)
    lengths = []
    for r in range(maxr + 1):
        if r not in rows:
            return False
        cols = rows[r]
        if cols != set(range(len(cols))):
            return False  # row must be a prefix 0..len-1
        lengths.append(len(cols))
    # non-increasing
    return all(lengths[i] >= lengths[i + 1] for i in range(len(lengths) - 1))


def _cells_to_partition(cells):
    rows = {}
    for (r, c) in cells:
        rows.setdefault(r, set()).add(c)
    if not rows:
        return ()
    maxr = max(rows)
    lam = tuple(len(rows.get(r, set())) for r in range(maxr + 1))
    while lam and lam[-1] == 0:
        lam = lam[:-1]
    return lam


def _connected(cells):
    """Edge-connected (rook adjacency) check."""
    if not cells:
        return True
    cells = set(cells)
    start = next(iter(cells))
    seen = {start}
    stack = [start]
    while stack:
        r, c = stack.pop()
        for nr, nc in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1)):
            if (nr, nc) in cells and (nr, nc) not in seen:
                seen.add((nr, nc))
                stack.append((nr, nc))
    return seen == cells


def _has_2x2(cells):
    cells = set(cells)
    for (r, c) in cells:
        if (r + 1, c) in cells and (r, c + 1) in cells and (r + 1, c + 1) in cells:
            return True
    return False


def apply_route2_cells(lam, e, R=None):
    """Enumerate e-ribbons by brute force over addable border strips.

    Returns {mu: coeff}.  R is ignored (cell-based), kept for signature parity.
    """
    base = _cells(lam)
    base_part = tuple(lam)

    # Candidate ribbon cells live in the region reachable by adding cells.
    # A cell (r,c) is a candidate addition if adding it keeps a valid Young
    # diagram at some stage.  We enumerate all size-e subsets of a bounded
    # candidate region and test the ribbon conditions on mu = base union S.
    # Bounded region: rows 0..len(lam)+e, cols 0..(lam[0] if lam else 0)+e.
    maxrow = len(lam) + e + 1
    maxcol = (lam[0] if lam else 0) + e + 1
    region = [(r, c) for r in range(maxrow) for c in range(maxcol)
              if (r, c) not in base]

    from itertools import combinations
    result = {}
    for S in combinations(region, e):
        Sset = set(S)
        mu_cells = base | Sset
        if not _is_partition_cells(mu_cells):
            continue
        # skew = Sset ; must be connected, no 2x2
        if not _connected(Sset):
            continue
        if _has_2x2(Sset):
            continue
        mu = _cells_to_partition(mu_cells)
        rows_spanned = len({r for (r, c) in Sset})
        h = rows_spanned - 1
        result[mu] = result.get(mu, sp.Integer(0)) + (-q ** (-1)) ** h

    return {mu: sp.expand(c) for mu, c in result.items() if sp.expand(c) != 0}
