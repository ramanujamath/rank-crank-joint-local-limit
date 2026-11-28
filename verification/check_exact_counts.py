"""Exact rank-crank joint counts J_n(r, c) compared with the theorems.

The dynamic program in partitions.py (validated against brute force for n <= 30) computes
the full table J_n(r, c). For n in the list below we report:
  * J_n(0,0) / (pi^2 p(n)/(81 n))                         (eq. (3); should tend to 1)
  * max_{|beta r|,|beta c| <= 2} |J_n(r,c)/(beta^2 p(n)) - f(beta r, beta c)|     (Theorem 1.1)
  * H_n(0) / (pi p(n)/(4 sqrt(6n)))                       (eq. (5))
  * max_{|beta k| <= 2} |H_n(k)/(beta p(n)) - e^{-beta k}/(1+e^{-beta k})^2|      (Theorem 1.2)
  * sup over a grid of |P(beta R <= x, beta C <= y) - F(x, y)|                   (Theorem 2.1)
  * Cov_n(R,C)/n, Corr_n(R,C), P_n(RC > 0), E_n|R-C| / (2 sqrt6 log2 sqrt n / pi)  (Corollary 2.5)
  * P_n(C > 0 | R = C) and sup_x |P_n(beta C <= x | R = C) - H_0(x)|                (Corollary 1.3)
The convergence is slow (beta = pi/sqrt(6n) is still 0.07 at n = 300); the check is that every
error decreases from n = 50 to the largest n.

Usage: python3 check_exact_counts.py [n1 n2 ...]     (default 50 100 200 300; about 90 s)
"""

import math
import sys
from fractions import Fraction

from partitions import joint_counts, p


def f(x, y):
    return 2 * math.exp(-x - y) / (1 + math.exp(-x) + math.exp(-y)) ** 3


def F(x, y):
    return 1 / (1 + math.exp(-x) + math.exp(-y))


def stats(n):
    J = joint_counts(n)
    P = p(n)
    assert sum(J.values()) == P
    b = math.pi / math.sqrt(6 * n)
    out = {}
    out["J00"] = J.get((0, 0), 0) / (math.pi ** 2 * P / (81 * n))
    A = 2.0
    R = int(A / b)
    out["loc2"] = max(abs(J.get((r, c), 0) / (b * b * P) - f(b * r, b * c))
                      for r in range(-R, R + 1) for c in range(-R, R + 1))
    H = {}
    for (r, c), v in J.items():
        H[r - c] = H.get(r - c, 0) + v
    out["H0"] = H.get(0, 0) / (math.pi * P / (4 * math.sqrt(6 * n)))
    K = int(2.0 / b)
    out["loc1"] = max(abs(H.get(k, 0) / (b * P) - math.exp(-b * k) / (1 + math.exp(-b * k)) ** 2)
                      for k in range(-K, K + 1))
    # distribution function on a grid
    keys = sorted(J)
    grid = [x / 2 for x in range(-8, 9)]
    worst = 0.0
    for x in grid:
        for y in grid:
            cnt = sum(v for (r, c), v in J.items() if b * r <= x and b * c <= y)
            worst = max(worst, abs(cnt / P - F(x, y)))
    out["dist"] = worst
    ER = sum(r * v for (r, c), v in J.items()) / P
    EC = sum(c * v for (r, c), v in J.items()) / P
    VR = sum((r - ER) ** 2 * v for (r, c), v in J.items()) / P
    VC = sum((c - EC) ** 2 * v for (r, c), v in J.items()) / P
    CV = sum((r - ER) * (c - EC) * v for (r, c), v in J.items()) / P
    out["cov"] = CV / n
    out["corr"] = CV / math.sqrt(VR * VC)
    out["sign"] = sum(v for (r, c), v in J.items() if r * c > 0) / P
    out["absdiff"] = sum(abs(r - c) * v for (r, c), v in J.items()) / P / (2 * math.sqrt(6) * math.log(2) * math.sqrt(n) / math.pi)
    diag = {c: v for (r, c), v in J.items() if r == c}
    tot = sum(diag.values())
    out["pos"] = sum(v for c, v in diag.items() if c > 0) / tot
    H0 = lambda x: 1 - (2 / (math.exp(x) + 2)) ** 2
    worst = 0.0
    for x in [i / 4 for i in range(-16, 17)]:
        cnt = sum(v for c, v in diag.items() if b * c <= x)
        worst = max(worst, abs(cnt / tot - H0(x)))
    out["cond"] = worst
    return out


def main():
    ns = [int(x) for x in sys.argv[1:]] or [50, 100, 200, 300]
    sys.setrecursionlimit(10000)
    rows = []
    print(f"{'n':>5} {'J00/asym':>9} {'Thm1.1 err':>10} {'H0/asym':>8} {'Thm1.2 err':>10} "
          f"{'F err':>7} {'Cov/n':>6} {'Corr':>6} {'P(RC>0)':>8} {'E|R-C|':>7} {'P(C>0|R=C)':>10} {'H0 err':>7}")
    for n in ns:
        s = stats(n)
        rows.append(s)
        print(f"{n:5d} {s['J00']:9.4f} {s['loc2']:10.4f} {s['H0']:8.4f} {s['loc1']:10.4f} "
              f"{s['dist']:7.4f} {s['cov']:6.3f} {s['corr']:6.3f} {s['sign']:8.4f} {s['absdiff']:7.4f} "
              f"{s['pos']:10.4f} {s['cond']:7.4f}")
    first, last = rows[0], rows[-1]
    assert abs(last["J00"] - 1) < abs(first["J00"] - 1)
    assert last["loc2"] < first["loc2"] and last["loc1"] < first["loc1"] and last["dist"] < first["dist"]
    assert abs(last["H0"] - 1) < 0.01  # already within 0.3% at n = 50
    assert abs(last["corr"] - 0.5) < abs(first["corr"] - 0.5) and abs(last["sign"] - 2 / 3) < abs(first["sign"] - 2 / 3)
    assert abs(last["pos"] - 4 / 9) < abs(first["pos"] - 4 / 9) and last["cond"] < first["cond"]
    print("Limits: J00/asym -> 1, errors -> 0, Cov/n -> 1, Corr -> 1/2, P(RC>0) -> 2/3, "
          "E|R-C| ratio -> 1, P(C>0|R=C) -> 4/9. Every error decreases from the first to the last n.")


if __name__ == "__main__":
    main()
