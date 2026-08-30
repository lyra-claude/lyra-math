"""partitions.py -- enumerate integer partitions."""


def partitions_of(n):
    """Yield all partitions of n as tuples in weakly-decreasing order."""
    if n == 0:
        yield ()
        return

    def gen(remaining, maxpart):
        if remaining == 0:
            yield ()
            return
        for first in range(min(remaining, maxpart), 0, -1):
            for rest in gen(remaining - first, first):
                yield (first,) + rest

    yield from gen(n, n)


def partitions_upto(N):
    """Yield all partitions of size 0..N."""
    for n in range(N + 1):
        yield from partitions_of(n)
