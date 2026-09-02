"""probe_encoding.py -- decide the k<->(c,d) encoding by REACHABILITY.

All four rules R1..R4 must be reachable by SOME ordered pair of integer
indices at level ell=2 (else the rule set is inconsistent with the
encoding).  We test candidate encodings and report which make all four
rules reachable, and whether the correction progressions are consistent
(the swapped/displayed wedge must live on the same integer lattice).

Candidate encodings map k in ZZ to (c, d), d in {0..ell-1}:
  A: k = ell*c + d      (c = k // ell,  d = k % ell)       'quotient content'
  B: k = c + n*d        (mixed radix, content mod n fast)   -- only valid k>=0
  C: c = k // ell, d = k % ell but content compared mod n (aligned)
"""

def enc_A(k, n, ell):
    return (k // ell, k % ell)

def reach_report(enc, n, ell, K=12):
    N = n * ell
    hits = {"R1": [], "R2": [], "R3": [], "R4": []}
    for k1 in range(-K, K + 1):
        for k2 in range(-K, K + 1):
            c1, d1 = enc(k1, n, ell)
            c2, d2 = enc(k2, n, ell)
            gamma = (c2 - c1) % N
            delta = (n * (d2 - d1)) % N
            if gamma == 0 and delta == 0:
                r = "R1"
            elif gamma > 0 and delta == 0:
                r = "R2"
            elif gamma == 0 and delta > 0:
                r = "R3"
            else:
                r = "R4"
            if len(hits[r]) < 3:
                hits[r].append((k1, k2, gamma, delta))
    return hits


if __name__ == "__main__":
    for (n, ell) in [(2, 2), (3, 2)]:
        print(f"--- enc_A  n={n} ell={ell}  N={n*ell} ---")
        h = reach_report(enc_A, n, ell)
        for r in ["R1", "R2", "R3", "R4"]:
            print(f"  {r}: {'REACHABLE '+str(h[r]) if h[r] else 'UNREACHABLE'}")
