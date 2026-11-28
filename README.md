# Joint local limits and coincidences of partition rank and crank


This paper studies the rank R and the crank C evaluated on the *same* uniformly random partition of n,
both scaled by β = π/√(6n).

* **Joint local limit (Theorem 1.1).** Let J_n(r,c) be the number of partitions of n with rank r and crank c. Then J_n(r,c) / (β² p(n)) → f(βr, βc), uniformly on compact sets, with f(x,y) = 2e^{−x−y}/(1+e^{−x}+e^{−y})³. In particular, J_n(r,c) ~ π² p(n)/(81n) for every fixed (r, c).
* **Difference (Theorem 1.2).** The difference R − C has a logistic local limit. For every fixed k, the number of partitions with R − C = k is asymptotic to π p(n)/(4√(6n)).
* **Conditional law (Corollary 1.3).** The paper gives the conditional law of βC given R − C = k. Among partitions with R = C, the proportion with positive rank tends to 4/9.
* **Distributional limit (Theorem 2.1).** (βR, βC) → (log X/Z, log X/Y), where X, Y and Z are independent exponential variables of rate 1. Consequences: Corr → 1/2, P(RC > 0) → 2/3, and E|R−C| ~ (2√6 log 2/π)√n.

## Contents

| Path | What it is |
|---|---|
| `manuscript/rank_crank_joint_law.tex` / `.pdf` | Revised paper (15 pages) |
| `verification/` | Python checks (standard library, plus numpy and scipy for the quadrature and the dynamic program) |
| `verification/run_all_output.txt` | Output of the latest full run |
| `AUDIT.md` | Audit notes |

## Verification

```bash
cd verification
python3 run_all.py        # about 2.5 minutes
```

| Script | What it checks |
|---|---|
| `check_definitions.py` | Rank and crank against Dyson's and Andrews–Garvan's generating functions (n ≤ 30). The marked product (2.2). The exact reductions (3.8) and (4.5), as bijections with vectors of nonnegative integers (n ≤ 22) |
| `check_formulas.py` | Every closed-form limit, by numerical quadrature: F, f, the logistic marginals, Var and Cov, P(RC>0) = 2/3, E\|R−C\| = 2 log 2, Γ(2+s)/(1+s+t), the integrals that combine to κ₀f, Σ(u), the diagonal integral and Λ_t, 4/9, ε_A and M_A, and the modulus identity (3.4) |
| `check_saddle.py` | (2.7) with exact p(n) up to n = 20000; the q-gamma characteristic function; Riemann-sum limits; the limit in Lemma 2.2 |
| `check_exact_counts.py` | **Exact J_n(r,c) for n ≤ 300**, from a dynamic program based on (3.8) and validated against brute force for n ≤ 30. Compares every quantity in the theorems with its limit (Table 1 of the paper) |

## Building the PDF

```bash
cd manuscript && latexmk -pdf rank_crank_joint_law.tex
```
