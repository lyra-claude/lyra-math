#!/usr/bin/env python3
"""
Independent computational attack on claim C5 (Step 3, level-1 Uglov q-Fock):
  For mu = e*lambda (every part multiplied by e), eps_i(mu) <= 1 for all i in Z/eZ.

Implemented from definitions, NOT copied from Clio's code.

Conventions:
  - partition mu = list of parts, weakly decreasing, positive; rows 0-indexed r=0,1,...,L-1.
  - residue of box (row r, col c) = (c - r) mod e.
  - addable node in row r: column mu[r], residue (mu[r] - r) mod e.
        valid iff r==0 or mu[r-1] > mu[r]  (row above strictly longer)
  - removable node in row r: column mu[r]-1, residue (mu[r]-1-r) mod e.
        valid iff mu[r] > (mu[r+1] if r+1<L else 0)   (row below strictly shorter)
  - new row r=L: new part of size 1, addable node col 0, residue (0 - L) mod e = -L mod e.
        always valid.
"""

from itertools import count

def partitions_upto(n):
    """All partitions of size 0..n, each as a weakly-decreasing tuple of positive ints."""
    out = []
    def gen(remaining, maxpart, prefix):
        out.append(tuple(prefix))
        for p in range(min(remaining, maxpart), 0, -1):
            gen(remaining - p, p, prefix + [p])
    for total in range(0, n+1):
        # generate partitions of exactly `total`
        def gen_exact(remaining, maxpart, prefix):
            if remaining == 0:
                out.append(tuple(prefix))
                return
            for p in range(min(remaining, maxpart), 0, -1):
                gen_exact(remaining - p, p, prefix + [p])
        gen_exact(total, total if total>0 else 0, [])
    # dedup
    return sorted(set(out))

def i_signature_word(mu, i, e):
    """
    Build the i-signature word in BOTTOM-UP reading order:
    largest row index first (deepest row read first), then decreasing to row 0.
    Within a single row, if the row contributes both an addable and removable i-node,
    we must order them consistently. Standard convention: within one row, the removable
    node (col mu_r - 1) is to the LEFT of the addable node (col mu_r). But for the
    signature reading, the standard rule reads nodes by their position; a single row of
    a partition can contribute at most: one addable (at its right end) and one removable
    (its rightmost existing cell). We record per-row symbols. For the cancellation we
    return the flat word in bottom-up row order.

    Returns list of 'A'/'R' symbols.
    We handle within-row ordering explicitly: in a fixed row both an addable-i and
    removable-i can only coexist if (mu_r - r) == (mu_r - 1 - r) mod e, impossible
    (differ by 1) unless e==1. So for e>=2 each row gives at most ONE i-symbol. We
    assert this and record it.
    """
    L = len(mu)
    word = []
    # rows r = L (new row), L-1, ..., 0  -> bottom-up means deepest first.
    # The "new row" r=L is the deepest possible addition, read first.
    # Read order: r from L down to 0.
    for r in range(L, -1, -1):
        symbols_here = []  # (col, symbol) to order within row if needed
        if r == L:
            # new row, size-1 part addable node at col 0
            res = (0 - L) % e
            if res == i % e:
                symbols_here.append((0, 'A'))
        else:
            mur = mu[r]
            # addable node in row r at column mur
            add_valid = (r == 0) or (mu[r-1] > mur)
            if add_valid:
                res_a = (mur - r) % e
                if res_a == i % e:
                    symbols_here.append((mur, 'A'))
            # removable node in row r at column mur-1
            below = mu[r+1] if r+1 < L else 0
            rem_valid = (mur > below) and (mur >= 1)
            if rem_valid:
                res_r = (mur - 1 - r) % e
                if res_r == i % e:
                    symbols_here.append((mur-1, 'R'))
        # within-row ordering: sanity check at most one for e>=2
        if e >= 2 and len(symbols_here) > 1:
            # would only happen if two i-nodes in same row; record but flag
            raise RuntimeError(f"Two i-nodes in one row! mu={mu} r={r} i={i} e={e} {symbols_here}")
        for col, sym in symbols_here:
            word.append(sym)
    return word

def cancel(word):
    """
    Cancel adjacent 'R' immediately followed by 'A' in reading order ("RA" -> "").
    Repeat to convergence. Return surviving word. eps = count of surviving 'R'.
    Use a stack: standard signature cancellation. Reading left to right, when we see
    an 'A' and top of stack is 'R', pop (cancel). Else push.
    Wait: we cancel substring 'R' then 'A'. In stack terms scanning left->right:
      push symbol; if we just pushed 'A' and the element below is 'R', they form R,A -> cancel.
    """
    stack = []
    for s in word:
        if s == 'A' and stack and stack[-1] == 'R':
            stack.pop()  # cancel the R with this A
        else:
            stack.append(s)
    return stack

def eps_i(mu, i, e):
    w = i_signature_word(mu, i, e)
    reduced = cancel(w)
    return sum(1 for s in reduced if s == 'R'), w, reduced

def main():
    max_size = 8
    es = [2,3,4,5]
    total = 0
    violations = []
    for e in es:
        lams = partitions_upto(max_size)
        for lam in lams:
            mu = tuple(p*e for p in lam)
            for i in range(e):
                eps, w, red = eps_i(mu, i, e)
                total += 1
                if eps > 1:
                    violations.append((e, lam, mu, i, eps, w, red))
    print(f"Checked {total} (e, lambda, i) triples with |lambda|<= {max_size}, e in {es}.")
    if violations:
        print(f"!!! {len(violations)} VIOLATIONS FOUND (eps_i > 1) !!!")
        for v in violations[:20]:
            print(v)
    else:
        print("No violations: eps_i(e*lambda) <= 1 in ALL checked cases.")

    # Verify the author's worked example: e=2, lambda=(5,3,2,1), mu=(10,6,4,2), i=1
    e=2; lam=(5,3,2,1); mu=tuple(p*e for p in lam)
    eps, w, red = eps_i(mu, 1, e)
    print(f"\nAuthor example e=2 lambda={lam} mu={mu} i=1:")
    print(f"  word (bottom-up) = {w}")
    print(f"  reduced = {red}, eps_1 = {eps}  (author claims word ARAR, reduced [A,R], eps=1)")

    # Also print distribution of eps values and word forms to check structural claim
    from collections import Counter
    formcount = Counter()
    for e in es:
        for lam in partitions_upto(max_size):
            mu = tuple(p*e for p in lam)
            for i in range(e):
                eps, w, red = eps_i(mu, i, e)
                formcount[''.join(w)] += 1 if False else 0
    # check the (AR)^n A^? structure: every word should match A? interleaved as (AR)*A?
    import re
    pat = re.compile(r'^(AR)*A?$')
    bad_forms = set()
    for e in es:
        for lam in partitions_upto(max_size):
            mu = tuple(p*e for p in lam)
            for i in range(e):
                _, w, _ = eps_i(mu, i, e)
                s = ''.join(w)
                if not pat.match(s):
                    bad_forms.add((e, lam, i, s))
    print(f"\nStructural check: words NOT matching (AR)^n A^? : {len(bad_forms)}")
    for b in list(bad_forms)[:20]:
        print("  ", b)

if __name__ == '__main__':
    main()
