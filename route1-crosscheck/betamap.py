"""betamap.py -- conversion between partitions and beta-sequences (charge s=0).

Conventions (from the spec):
  - Partition lambda = (l_1 >= l_2 >= ... >= l_R >= 0), truncated to length R by
    padding with trailing zeros.
  - beta-sequence (charge 0): k_r = l_r - r + 1 for r = 1..R.
    These are strictly decreasing integers.
  - The vacuum |emptyset> is the descending tail k_r = -r + 1, i.e.
    (0, -1, -2, -3, ...).
  - A wedge factor list is stored as a tuple of the k_r in strictly DECREASING
    order (that is exactly the beta-sequence of a partition).

The inverse map: given a strictly-decreasing integer sequence (k_1,...,k_R),
recover lambda_r = k_r + r - 1.  For it to be a genuine partition relative to
the vacuum tail, the sequence must be the beta-sequence of some partition, i.e.
the resulting lambda_r must be non-increasing and eventually 0.
"""


def partition_to_beta(lam, R):
    """Return the beta-sequence (tuple of length R, strictly decreasing) of lam.

    lam: iterable of non-increasing non-negative ints (a partition).
    R:   truncation length; must be >= len(lam).
    """
    lam = list(lam)
    assert R >= len(lam), f"R={R} too small for partition of length {len(lam)}"
    # pad with zeros
    padded = lam + [0] * (R - len(lam))
    return tuple(padded[r] - r for r in range(R))  # r is 0-indexed => k_{r+1}=l-(r+1)+1 = l - r


def beta_to_partition(beta):
    """Inverse: given a strictly-decreasing beta-sequence, return the partition.

    Returns the partition as a tuple with trailing zeros stripped.
    Raises ValueError if beta is not a valid beta-sequence of a partition
    (i.e. not strictly decreasing, or does not reduce to the vacuum tail).
    """
    beta = list(beta)
    R = len(beta)
    # strictly decreasing check
    for i in range(R - 1):
        if not beta[i] > beta[i + 1]:
            raise ValueError(f"beta not strictly decreasing at {i}: {beta}")
    # lambda_r = k_r + r - 1 with r 1-indexed; here r0 = r-1 is 0-indexed
    lam = [beta[r0] + r0 for r0 in range(R)]  # k_{r0+1} + (r0+1) - 1 = beta[r0] + r0
    # must be non-increasing and non-negative
    for i in range(R - 1):
        if lam[i] < lam[i + 1]:
            raise ValueError(f"not a partition (increasing) at {i}: {lam}")
    if lam and lam[-1] < 0:
        raise ValueError(f"not a partition (negative last part): {lam}")
    # strip trailing zeros
    while lam and lam[-1] == 0:
        lam.pop()
    return tuple(lam)


def vacuum_beta(R):
    """The beta-sequence of the empty partition: (0, -1, -2, ..., -(R-1))."""
    return tuple(-r for r in range(R))
