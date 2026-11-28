"""Numerical checks of the analytic inputs (Sections 2-3).

  * (13): p(n) r^n / P(r) ~ sqrt(3)/(pi sqrt(2 pi)) beta^{3/2}, r = e^-beta, beta = pi/sqrt(6n),
    using exact p(n) (pentagonal recurrence) up to n = 20000;
  * the q-gamma formula for the characteristic function of beta * sum_{j>=2} G_j - log(1/beta),
    and its convergence to Gamma(2 - iv);
  * the Riemann-sum limits beta Var D -> v(u), beta^2 Cov(D, W) -> b(u), beta^3 Var W -> pi^2/3,
    and mu_W = n + O(1/beta);
  * Lemma 2.2: beta^{-s} H(r) -> e^{-e^{-x}} Gamma(2+s)/(1+s+t) for imaginary s, t;
  * Lemma 2.4 input: beta E T_j = h(beta j) + O(beta).

Usage: python3 check_saddle.py
"""

import cmath
import math

import numpy as np
from scipy import special

from partitions import p


def logP(r, terms=None):
    """log P(r) = -sum log(1 - r^j)."""
    s = 0.0
    j = 1
    while True:
        t = r ** j
        if t < 1e-18:
            break
        s -= math.log1p(-t)
        j += 1
    return s


def main():
    import sys
    sys.setrecursionlimit(100000)
    # (13)
    const = math.sqrt(3) / (math.pi * math.sqrt(2 * math.pi))
    ratios = []
    for n in [100, 1000, 5000, 20000]:
        for m in range(0, n + 1, 500):
            p(m)
        b = math.pi / math.sqrt(6 * n)
        lp = math.log(p(n))
        val = math.exp(lp - b * n - logP(math.exp(-b)))
        ratios.append(val / (const * b ** 1.5))
    assert abs(ratios[-1] - 1) < 0.01 and abs(ratios[-1] - 1) < abs(ratios[0] - 1)
    print("(13): p(n) r^n/P(r) / (kappa0 beta^1.5) = " + ", ".join(f"{x:.5f}" for x in ratios)
          + " for n = 100, 1000, 5000, 20000.")
    # q-gamma characteristic function
    for beta in [0.05, 0.01, 0.002]:
        q = math.exp(-beta)
        for v in [0.7, -1.3, 2.0]:
            lhs = 1.0 + 0j
            j = 2
            while q ** j > 1e-17:
                lhs *= (1 - q ** j) / (1 - q ** j * cmath.exp(1j * v * beta))
                j += 1
            lhs *= cmath.exp(-1j * v * math.log(1 / beta))
            limit = special.gamma(2 - 1j * v)
            err = abs(lhs - limit)
        print(f"  beta = {beta}: |E e^(iv(beta N - log 1/beta)) - Gamma(2 - iv)| = {err:.2e} (v = 2)")
    # Riemann-sum limits
    beta = 1e-3
    q = math.exp(-beta)
    V = math.pi ** 2 / 3
    for u in [0.3, 1.0, 2.5]:
        a = int(u / beta)
        j = np.arange(a + 1, int(60 / beta))
        rho = np.exp(-beta * j) / (1 - np.exp(-beta * j)) ** 2
        vu = 1 / math.expm1(u); bu = u / math.expm1(u) - math.log(-math.expm1(-u))
        assert abs(beta * rho.sum() - vu) < 5 * beta * 10
        assert abs(beta ** 2 * (j * rho).sum() - bu) < 5 * beta * 10
    j = np.arange(2, int(60 / beta))
    rho = np.exp(-beta * j) / (1 - np.exp(-beta * j)) ** 2
    assert abs(beta ** 3 * (j * j * rho).sum() - V) < 1e-2
    n = math.pi ** 2 / (6 * beta ** 2)
    muW = (j / np.expm1(beta * j)).sum()
    assert abs(muW - n) * beta < 2
    print(f"Riemann sums at beta = 1e-3: v(u), b(u), V = pi^2/3 reproduced; (mu_W - n) * beta = {(muW - n) * beta:.3f}.")
    # Lemma 2.2
    for beta in [0.02, 0.005, 0.001]:
        r = math.exp(-beta)
        s, t, x = 0.4j, -0.7j, 0.3
        z = r ** s
        w = r ** t
        ell = math.floor((math.log(1 / beta) + x) / beta)
        # H(r) = (r;r)/(zr;r) * (1-zr)/(1-zwr) * (z r^{ell+1}; r)
        logH = 0j
        j = 1
        while r ** j > 1e-17:
            logH += cmath.log(1 - r ** j) - cmath.log(1 - z * r ** j)
            j += 1
        logH += cmath.log(1 - z * r) - cmath.log(1 - z * w * r)
        j = ell + 1
        while r ** j > 1e-17:
            logH += cmath.log(1 - z * r ** j)
            j += 1
        val = cmath.exp(logH) * beta ** (-s)
        lim = math.exp(-math.exp(-x)) * special.gamma(2 + s) / (1 + s + t)
        print(f"  Lemma 2.2, beta = {beta}: |beta^-s H(r) - limit| = {abs(val - lim):.2e}")
    assert abs(val - lim) < 0.01
    # Lemma 2.4 mean
    beta = 1e-3
    for u in [0.2, 1.0, 3.0]:
        jj = int(u / beta)
        k = np.arange(jj + 1, int(60 / beta))
        val = beta * (1 / np.expm1(beta * k)).sum()
        assert abs(val - (-math.log(-math.expm1(-u)))) < 10 * beta
    print("Lemma 2.4: beta E T_j = h(beta j) + O(beta) at beta = 1e-3.")


if __name__ == "__main__":
    main()
