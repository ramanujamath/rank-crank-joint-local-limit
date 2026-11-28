"""Partitions, rank, crank, and an exact dynamic program for the joint rank-crank counts."""

from collections import Counter
from functools import lru_cache

import numpy as np


def partitions(n, maxpart=None):
    """All partitions of n as weakly decreasing tuples."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for first in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - first, first):
            yield (first,) + rest


def rank(lam):
    return lam[0] - len(lam)


def crank(lam):
    ones = lam.count(1)
    if ones == 0:
        return lam[0]
    return sum(1 for x in lam if x > ones) - ones


def brute_joint(n):
    return Counter((rank(l), crank(l)) for l in partitions(n))


@lru_cache(None)
def p(n):
    """Partition numbers by Euler's pentagonal recurrence (exact)."""
    if n < 0:
        return 0
    if n == 0:
        return 1
    s = 0
    k = 1
    while True:
        g1 = k * (3 * k - 1) // 2
        if g1 > n:
            break
        sign = 1 if k % 2 else -1
        s += sign * p(n - g1)
        g2 = k * (3 * k + 1) // 2
        if g2 <= n:
            s += sign * p(n - g2)
        k += 1
    return s


def joint_counts(n):
    """Exact J_n(r, c) for all (r, c), as a Counter, by a dynamic program.

    Uses the decomposition of the paper: a partition with O = a ones and largest part l is
    a ones, one forced copy of l, and an arbitrary multiset of parts in [2, l]. For each a,
    a dynamic program over the parts j = 2, 3, ... tracks (size, number of parts <= a,
    number of parts > a) of multisets of parts >= 2.
    """
    J = Counter()
    if n == 1:
        J[(0, -1)] += 1   # the partition (1): rank 0, crank 0 - 1 = -1
        return J
    # a = n: the partition 1^n
    J[(1 - n, -n)] += 1
    # a = 0: no ones; C = L, R = L - K
    m = n
    dp = np.zeros((m + 1, m // 2 + 2), dtype=np.int64)  # [size, parts]
    dp[0, 0] = 1
    for j in range(2, m + 1):
        for s in range(j, m + 1):
            dp[s, 1:] += dp[s - j, :-1]
        # largest part exactly j: one forced copy of j plus a multiset of parts in [2, j]
        row = dp[m - j]
        for K, cnt in enumerate(row):
            if cnt:
                J[(j - (K + 1), j)] += int(cnt)
    # 1 <= a <= n - 2 (at least one part >= 2 remains, so n - a >= 2)
    for a in range(1, n - 1):
        m = n - a
        H = m // 2 + 2
        dp = np.zeros((m + 1, H, H), dtype=np.int64)  # [size, parts in [2,a], parts > a]
        dp[0, 0, 0] = 1
        for j in range(2, m + 1):
            big = j > a
            for s in range(j, m + 1):
                if big:
                    dp[s, :, 1:] += dp[s - j, :, :-1]
                else:
                    dp[s, 1:, :] += dp[s - j, :-1, :]
            # largest part exactly j: forced copy of j plus multiset counted in dp[m - j]
            sub = dp[m - j]
            nz = np.nonzero(sub)
            for ks, kb in zip(*nz):
                cnt = int(sub[ks, kb])
                K = a + ks + kb + 1
                T = kb + (1 if big else 0)
                J[(j - K, T - a)] += cnt
    return J
