# Audit notes

This compares the revised manuscript with the draft `Rank_Crank_Joint_Law.pdf` (20 pages).

## Verdict

**I found no mathematical error.** I checked every step by hand:

- **Lemma 2.2**: the factorization of the marked product; the coefficient transfer, including the error on the major arc using (13); and the evaluation of H(r) via the r-gamma function.
- **Corollary 2.3**: the moment identity.
- **Lemma 2.4**: the concentration of T_j.
- **Theorem 2.1** and **Corollary 2.5**.
- **Lemma 3.1**:
  - the q-gamma formula;
  - the Riemann-sum limits for Σ(u);
  - the third-moment bounds;
  - the asymptotic independence;
  - the Fourier inversion, including the absence of extra lattice peaks;
  - the exponential tilt.
- **The reduction (23)** and its targets; the tail bounds (24)–(27).
- **The evaluation of the density**: the integrals A₀·g₂ and the Gaussian marginal combine to κ₀f.
- **Lemmas 4.1–4.2**, including the α₀ = π neighbourhood and the O = 0 case.
- **Proposition 4.3**: ε_A, M_A and the limit 2/(1+e^{A−1}).
- **Theorem 1.2** and **Corollary 1.3**: the closed forms for ∫f(x+t, x) dx and for H_t.

Every exact or closed-form statement is also checked by computer; see `verification/`. In particular, the full table of J_n(r,c) was computed exactly for n ≤ 300. Every quantity in the theorems moves towards its predicted limit:

- J_n(0,0) ratio: 0.942 at n = 50, 0.975 at n = 300.
- Corr: 0.601 at n = 50, 0.529 at n = 300.
- P(R = C > 0 | R = C): 0.333 at n = 50, 0.405 at n = 300 (limit 4/9).
- Δ_n(0) ratio: already within 0.5% at n = 50.

## Points corrected or clarified in the revision

1. **Exponential tilt (proof of Lemma 3.1).** The final display reads "≤ Cβ exp(−λd + 3C₁λ²/(2β))". The prefactor should be **Cβ³**: the tilted point probabilities are O(β³), and the stated conclusion (17) has β³. The factor 3/2 should be 1/2, from the second-order Taylor bound on K_D. Neither slip affects the conclusion.
2. **Notation clashes.**
   - H meant four things: the count H_n(k), the factor H(q), the conditional distribution function H_t, and the cut-offs H, B. They are now Δ_n(k), 𝓗(q), Λ_t, and ξ₀, x₀.
   - V meant π²/3 and also X+Y; π²/3 is now ν.
   - W meant both a statistic and a limit variable; the limit variable is now Υ.
   - The constants C, c clashed with the crank C and crank value c; they are now C_*, c_*.
   - The limit variables 𝓡, 𝓒 are now in sans-serif.
3. **Reduction (23).** The revision says explicitly how the targets arise: K = a + 1 + N_ℓ, T_a = 1 + D_{a,ℓ}, and |λ| = a + ℓ + W_ℓ. It also says what each factor of (1−q)q^{a+ℓ}(q^{ℓ+1};q)_∞ means.
4. **Definitions.** The revision now defines, before first use:
   - characteristic functions, exponential and geometric variables, and the Boltzmann measure;
   - the logistic and Gumbel distributions, the q-Pochhammer symbol and the r-gamma function;
   - the conjugate partition and shifted diagonals.
   The crank is also explained in words.
5. **Constants.** κ₀ in (13) and κ₀ = 1/√(2πν) in Section 3 are noted to be the same constant.
6. **Small corrections.** The address now reads "Phase II" (the draft has "Phi II"). The AI-assistance statement is updated.

## Not checked

The external inputs are used as cited. The computations are consistent with all of them.

- Szekeres's local theorem.
- Fristedt's Theorem 2.5, Proposition 4.1 and Lemma 4.5.
- The moment asymptotics of Bringmann–Mahlburg–Rhoades.
- The DLMF q-gamma limit.

I did not verify the exact theorem, page and equation numbers in these citations.
