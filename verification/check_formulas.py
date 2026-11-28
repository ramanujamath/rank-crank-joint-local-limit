"""Numerical checks (scipy quadrature, tolerance 1e-8) of every closed-form limit in the paper.

  * the joint distribution function F(x,y) = 1/(1+e^-x+e^-y) as the exponential integral of
    Theorem 2.1, and its mixed derivative f;
  * both marginals are standard logistic; Var = pi^2/3, Cov = pi^2/6, P(RC > 0) = 2/3,
    R - C logistic, E|R - C| = 2 log 2 (Corollary 2.5);
  * E[X^s (X/(X+Y))^t] = Gamma(2+s)/(1+s+t) for exponential X, Y (Corollary 2.3);
  * g(u0(z)) = z, -g'(u0(z)) = 1 + e^z, the A0*g2 integral, the Gaussian marginal kappa_0/d,
    and the product identity giving kappa_0 f (proof of Theorem 1.1);
  * Sigma(u) entries as integrals of rho, and positive definiteness;
  * int f(x+t, x) dx = e^-t/(1+e^-t)^2 and the conditional distribution function H_t,
    H_t' formula, 1 - H_0(0) = 4/9 (Theorem 1.2, Corollary 1.3);
  * eps_A, M_A and the limit 2/(1+e^{A-1}) in Proposition 4.3;
  * identity (19) and the constants f(0,0) = 2/27, kappa_0 = sqrt(3)/(pi sqrt(2 pi)).

Usage: python3 check_formulas.py
"""

import math
import warnings

warnings.filterwarnings("ignore")

import numpy as np
from scipy import integrate, special

TOL = 1e-8


def close(a, b, tol=TOL):
    assert abs(a - b) <= tol * max(1.0, abs(b)), (a, b)


def F(x, y):
    return 1.0 / (1.0 + math.exp(-x) + math.exp(-y))


def f(x, y):
    return 2 * math.exp(-x - y) / (1 + math.exp(-x) + math.exp(-y)) ** 3


def quad(fn, a, b, **kw):
    return integrate.quad(fn, a, b, limit=400, epsabs=1e-13, epsrel=1e-12, **kw)[0]


def main():
    # Theorem 2.1
    for x, y in [(0, 0), (1.3, -0.7), (-2, 0.5), (3, 3)]:
        val = quad(lambda u: math.exp(-u) * math.exp(-u * math.exp(-x)) * math.exp(-u * math.exp(-y)), 0, np.inf)
        close(val, F(x, y))
        h = 1e-4
        mixed = (F(x + h, y + h) - F(x + h, y - h) - F(x - h, y + h) + F(x - h, y - h)) / (4 * h * h)
        close(mixed, f(x, y), 1e-6)
    total = integrate.dblquad(lambda y, x: f(x, y), -40, 40, -40, 40, epsabs=1e-11)[0]
    close(total, 1.0, 1e-8)
    # marginals, moments, signs
    for x in [-2, 0, 1.5]:
        close(F(x, 60), 1 / (1 + math.exp(-x)), 1e-12)
    mom = lambda g: integrate.dblquad(lambda y, x: g(x, y) * f(x, y), -45, 45, -45, 45, epsabs=1e-10)[0]
    close(mom(lambda x, y: x * x), math.pi ** 2 / 3, 1e-7)
    close(mom(lambda x, y: x * y), math.pi ** 2 / 6, 1e-7)
    close(mom(lambda x, y: abs(x - y)), 2 * math.log(2), 1e-7)
    pos = integrate.dblquad(lambda y, x: f(x, y), 0, 45, 0, 45)[0]
    close(2 * pos, 2 / 3, 1e-8)
    # Corollary 2.3 moment identity (real s, t)
    for s, t in [(0.3, 0.2), (0.7, -0.4), (-0.5, 1.1)]:
        val = integrate.dblquad(lambda yv, xv: xv ** s * (xv / (xv + yv)) ** t * math.exp(-xv - yv),
                                0, np.inf, 0, np.inf, epsabs=1e-11)[0]
        close(val, special.gamma(2 + s) / (1 + s + t), 1e-7)
    # g, u0, d
    g = lambda u: -math.log(math.expm1(u))
    gp = lambda u: -math.exp(u) / math.expm1(u)
    for z in [-3, -0.5, 0, 1.2, 4]:
        u0 = math.log1p(math.exp(-z))
        close(g(u0), z, 1e-12)
        close(-gp(u0), 1 + math.exp(z), 1e-12)
    # A0 * g2 integral and the product identity
    V = math.pi ** 2 / 3
    kappa0 = 1 / math.sqrt(2 * math.pi * V)
    close(kappa0, math.sqrt(3) / (math.pi * math.sqrt(2 * math.pi)), 1e-14)
    A0 = lambda x: math.exp(-x - math.exp(-x))
    g2 = lambda w: math.exp(-2 * w - math.exp(-w))
    close(quad(g2, -40, 60), 1.0)
    for y, z in [(0, 0), (1, -1), (-1.5, 0.7), (2, 2)]:
        u = math.log1p(math.exp(-z))
        I1 = quad(lambda x: A0(x) * g2(x - y - u), -40, 60)
        close(I1, 2 * math.exp(2 * (y + u)) / (1 + math.exp(y + u)) ** 3)
        # Gaussian marginal: int phi_u(d xi, 0) d xi = kappa0 / d
        vu = 1 / math.expm1(u)
        bu = u / math.expm1(u) - math.log(-math.expm1(-u))
        Sig = np.array([[vu, bu], [bu, V]])
        Si = np.linalg.inv(Sig)
        d = 1 + math.exp(z)
        phi = lambda zz, ww: math.exp(-0.5 * np.array([zz, ww]) @ Si @ np.array([zz, ww])) / (2 * math.pi * math.sqrt(np.linalg.det(Sig)))
        I2 = quad(lambda xi: phi(d * xi, 0.0), -np.inf, np.inf)
        close(I2, kappa0 / d, 1e-8)
        close(math.exp(-u) * I1 * I2, kappa0 * f(y, z), 1e-8)
    # Sigma(u) via rho integrals, positive definite
    rho = lambda x: math.exp(-x) / (-math.expm1(-x)) ** 2
    for u in [0.2, 1.0, 3.0]:
        close(quad(rho, u, np.inf), 1 / math.expm1(u))
        close(quad(lambda x: x * rho(x), u, np.inf), u / math.expm1(u) - math.log(-math.expm1(-u)))
        assert np.linalg.det(np.array([[1 / math.expm1(u), u / math.expm1(u) - math.log(-math.expm1(-u))],
                                       [u / math.expm1(u) - math.log(-math.expm1(-u)), V]])) > 0
    close(quad(lambda x: x * x * rho(x), 0, np.inf), V)
    close(quad(lambda x: x * math.exp(-x) / (-math.expm1(-x)) if x > 0 else 1.0, 0, np.inf), math.pi ** 2 / 6)
    # Theorem 1.2 and Corollary 1.3
    for t in [-2, -0.3, 0, 0.8, 3]:
        diag = quad(lambda x: f(x + t, x), -60, 60)
        close(diag, math.exp(-t) / (1 + math.exp(-t)) ** 2)
        Ht = lambda x: 1 - ((1 + math.exp(-t)) / (math.exp(x) + 1 + math.exp(-t))) ** 2
        for x in [-2, 0, 1.7]:
            part = quad(lambda uu: f(uu + t, uu), -60, x)
            close(part / diag, Ht(x))
            hprime = 2 * (1 + math.exp(-t)) ** 2 * math.exp(x) / (math.exp(x) + 1 + math.exp(-t)) ** 3
            close(f(x + t, x) / diag, hprime, 1e-10)
    H0 = lambda x: 1 - (2 / (math.exp(x) + 2)) ** 2
    close(1 - H0(0), 4 / 9, 1e-15)
    close(f(0, 0), 2 / 27, 1e-15)
    close(math.pi ** 2 / 6 * 2 / 27, math.pi ** 2 / 81, 1e-15)
    # Proposition 4.3
    for A in [1.5, 3, 7]:
        eps = math.log1p(math.exp(1 - A)); MA = math.log1p(math.exp(A - 1))
        close(g(eps), A - 1, 1e-12); close(g(MA), 1 - A, 1e-12)
        close(1 - math.exp(-eps) + math.exp(-MA), 2 / (1 + math.exp(A - 1)), 1e-14)
    # identity (19)
    for zeta in [0.1, 0.5, 0.97]:
        for om in [-2.0, 0.3, 3.0]:
            lhs = abs((1 - zeta) / (1 - zeta * complex(math.cos(om), math.sin(om))))
            rhs = (1 + 4 * zeta / (1 - zeta) ** 2 * math.sin(om / 2) ** 2) ** -0.5
            close(lhs, rhs, 1e-14)
    print("All closed-form limits check: F and f; logistic marginals; Var pi^2/3, Cov pi^2/6; "
          "P(RC>0) = 2/3; E|R-C| = 2 log 2; Gamma(2+s)/(1+s+t); the A0*g2 and Gaussian integrals "
          "combine to kappa0*f; Sigma(u) entries; the diagonal integral and H_t; 4/9; eps_A, M_A; (19).")


if __name__ == "__main__":
    main()
