"""Exact checks of the definitions and combinatorial identities (brute force, n <= 30).

  * rank and crank agree with the classical generating functions:
      sum N(m,n) z^m q^n = 1 + sum_{k>=1} q^{k^2} / ((zq;q)_k (q/z;q)_k)          (Dyson rank),
      sum M(m,n) z^m q^n = prod_{k>=1} (1-q^k) / ((1-zq^k)(1-q^k/z))  for n >= 2   (Andrews-Garvan crank);
  * identity (2.1) of the revision (eq. (8) of the draft): partitions with largest part <= l,
    marked by number of parts and number of ones;
  * the exact reductions (23)/(34) of the draft: for every a >= 1 and l, partitions with
    O = a, L = l are in bijection with vectors (G_2, ..., G_l) of nonnegative integers, with
    the stated linear targets for rank, crank and R - C;
  * when O = 0, R - C = -K, so R = C forces O >= 1.

Usage: python3 check_definitions.py
"""

from collections import Counter, defaultdict
from itertools import product

from partitions import crank, partitions, rank

NMAX = 30


# Laurent series in z with coefficients that are power series in q: dict[(zexp, qexp)] -> int
def mul(A, B, qmax):
    C = defaultdict(int)
    for (za, qa), ca in A.items():
        for (zb, qb), cb in B.items():
            if qa + qb <= qmax:
                C[(za + zb, qa + qb)] += ca * cb
    return {k: v for k, v in C.items() if v}


def inv_one_minus(zexp, qexp, qmax):
    """1/(1 - z^zexp q^qexp) as a series up to q^qmax."""
    out = {}
    k = 0
    while k * qexp <= qmax:
        out[(k * zexp, k * qexp)] = 1
        k += 1
    return out


def rank_gf(qmax):
    total = defaultdict(int)
    total[(0, 0)] = 1
    k = 1
    while k * k <= qmax:
        term = {(0, k * k): 1}
        for j in range(1, k + 1):
            term = mul(term, inv_one_minus(1, j, qmax), qmax)
            term = mul(term, inv_one_minus(-1, j, qmax), qmax)
        for key, v in term.items():
            total[key] += v
        k += 1
    return total


def crank_gf(qmax):
    G = {(0, 0): 1}
    for k in range(1, qmax + 1):
        G = mul(G, {(0, 0): 1, (0, k): -1}, qmax)
        G = mul(G, inv_one_minus(1, k, qmax), qmax)
        G = mul(G, inv_one_minus(-1, k, qmax), qmax)
    return G


def count_vectors(l, a, n_target, d_target, w_target):
    """Number of (G_2..G_l) >= 0 with sum G = n_target, sum_{j>a} G_j = d_target, sum j G_j = w_target."""
    # dynamic program over j
    states = Counter({(0, 0, 0): 1})
    for j in range(2, l + 1):
        new = Counter()
        for (N, Dd, W), c in states.items():
            g = 0
            while W + j * g <= w_target and N + g <= n_target:
                new[(N + g, Dd + (g if j > a else 0), W + j * g)] += c
                g += 1
        states = new
    return states[(n_target, d_target, w_target)]


def main():
    # generating functions
    RG = rank_gf(NMAX)
    CG = crank_gf(NMAX)
    for n in range(1, NMAX + 1):
        ranks = Counter(rank(l) for l in partitions(n))
        cranks = Counter(crank(l) for l in partitions(n))
        assert ranks == Counter({m: RG.get((m, n), 0) for m in range(-n, n + 1) if RG.get((m, n), 0)}), n
        if n >= 2:
            assert cranks == Counter({m: CG.get((m, n), 0) for m in range(-n, n + 1) if CG.get((m, n), 0)}), n
    print(f"rank and crank match the Dyson and Andrews-Garvan generating functions for n <= {NMAX}.")
    # identity (8): coefficients of 1/(1 - z w q) prod_{j=2}^l 1/(1 - z q^j)
    for l in range(1, 12):
        lhs = Counter()
        for n in range(0, 21):
            for lam in partitions(n, l):
                lhs[(n, len(lam), lam.count(1))] += 1
        # build rhs by a product expansion
        series = Counter({(0, 0, 0): 1})
        for j in range(1, l + 1):
            new = Counter()
            for (s, K, O), c in series.items():
                g = 0
                while s + j * g <= 20:
                    new[(s + j * g, K + g, O + (g if j == 1 else 0))] += c
                    g += 1
            series = new
        assert lhs == series, l
    print("Identity (8): the marked generating function for L <= l checks for l <= 11, n <= 20.")
    # reductions (23) and (34)
    checked = 0
    for n in range(2, 23):
        byclass = Counter()
        diff = Counter()
        for lam in partitions(n):
            O = lam.count(1)
            if O == 0:
                assert rank(lam) - crank(lam) == -len(lam)
                continue
            if len(lam) == O:
                continue  # all ones: L = 1, no forced part >= 2 in the reduction
            byclass[(O, lam[0], rank(lam), crank(lam))] += 1
            diff[(O, lam[0], rank(lam) - crank(lam))] += 1
        for (a, l, r, c), cnt in byclass.items():
            if l > a:
                assert cnt == count_vectors(l, a, l - r - a - 1, a + c - 1, n - a - l), (n, a, l, r, c)
                checked += 1
        for (a, l, k), cnt in diff.items():
            delta = 1 if l > a else 0
            # E = N + D = l - 1 - delta - k; count vectors with that E and W
            tot = 0
            E = l - 1 - delta - k
            for N in range(0, E + 1):
                tot += count_vectors(l, a, N, E - N, n - a - l)
            assert cnt == tot, (n, a, l, k)
            checked += 1
    print(f"Reductions (23) and (34): {checked} (n, a, l, r, c) / (n, a, l, k) classes match the "
          f"geometric-vector counts for n <= 22; O = 0 gives R - C = -K.")


if __name__ == "__main__":
    main()
