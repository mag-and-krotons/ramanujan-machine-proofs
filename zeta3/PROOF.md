# Proofs of the two ζ(3) continued fractions: 8/(7ζ(3)) and 12/(7ζ(3))

Abhijit Singh, ORCID 0009-0002-7161-1805

These are the two fractions listed as "new and unproven" in the site's ζ(3) results (zeta3.pdf):

| | value | aₙ | bₙ |
|---|---|---|---|
| Z1 | 8/(7ζ(3)) | (2n+1)(3n(n+1)+1) | −n⁶ |
| Z2 | 12/(7ζ(3)) | (2n+1)(5n(n+1)+2) | −16n⁶ |

Each fraction reads a₀ + b₁/(a₁ + b₂/(a₂ + ⋯)).

**Notation.**
- λ(3) = Σ_{m≥0} 1/(2m+1)³ = 7ζ(3)/8: ζ(3) read over the odd positions only, that is, at the half-integers m + ½.
- O_r(k) = Σ_{m<k} 1/(2m+1)^r.

## 0. What has to be shown
Let pₙ and qₙ be the sequences with p₋₁ = 1, p₀ = a₀, q₋₁ = 0, q₀ = 1, both obeying uₙ = aₙuₙ₋₁ + bₙuₙ₋₂. Then pₙ/qₙ are the convergents, and the fraction equals lim pₙ/qₙ. So it is enough to show:
- qₙ/pₙ → λ(3) for Z1;
- qₙ/pₙ → (2/3)λ(3) for Z2.

## 1. Z1 = 8/(7ζ(3))

**The denominators.** Let s_N = Σ_k C(N,k)² C(2k,N)². Then p_{N−1} = N!³ s_N / 4^N.

This holds at N = 1, 2 (p₀ = 1, p₁ = 20, s₁ = 4, s₂ = 40). The recurrence (n+1)³s_{n+1} = 4(2n+1)(3n²+3n+1)sₙ − 16n³s_{n−1}, multiplied by n!³/4^{n+1}, is exactly the fraction's recurrence for pₙ. The recurrence for s itself follows from the certificate in step 2, by summing its double-pole coefficients.

**The linear form.** Read the weight C(N,k)C(2k,N) = (2k)!/(k!(N−k)!(2k−N)!) as positions. The factor (2k)!/(2k−N)! is Π_{j<N} (2k − j), the whole and half positions together. Hence the rational function

  R_N(t) = Π_{j=0}^{N−1} (t + j/2)² / Π_{i=0}^{N} (t+i)²

has double-pole coefficients α_k = A(N,k)/4^N at t = −k, where A(N,k) = C(N,k)²C(2k,N)². Since R_N(t) ~ 1/t², the simple-pole coefficients β_k sum to 0. Set

  Λ_N = −½ Σ_{t = ½, 3/2, 5/2, …} R_N′(t).

Since Σ_{t∈½+ℕ} 1/(t+k)^r = 2^r (λ(r) − O_r(k)) and Σβ_k = 0, we get

  4^N Λ_N = 8 s_N λ(3) − Y_N,  Y_N = 4^N (8 Σ_k α_k O₃(k) + 2 Σ_k β_k O₂(k)) ∈ ℚ.

**2. Recurrence (certificate).** Let L S_N = (N+2)³S_{N+2} − (2N+3)(3(N+1)²+3(N+1)+1)S_{N+1} + (N+1)³S_N. Then

  L R_N(t) = G(N,t+1) − G(N,t),  G = R_N(t) · (t−½)² · P(N,t) / (t+N+1)²,
  P = −(7N³ + 16N²t + 22N² + 8Nt² + 40Nt + 20N + 12t² + 24t + 4).

Differentiate in t and sum over t = ½, 3/2, …. The sum telescopes to G′(∞) − G′(½). G′(½) = 0 because of the double factor (t−½)², and G′(t) = O(1/t²). Hence LΛ_N = 0, so 4^N Λ_N obeys the s-recurrence, and therefore so does Y_N.

**3. The companion is the fraction's numerator.** Set B_N = 4^N q_{N−1}/N!³. It obeys the s-recurrence for the same reason pₙ does. B₁ = 4 = Y₁/8 (R₁ = 1/(t+1)², α₁ = 1) and B₂ = 42 = Y₂/8. Hence B_N = Y_N/8 for all N. (Checked for N ≤ 7 in `match1.py`.)

**4. Smallness.** For t ≥ ½, pair (t + j/2) with (t + j): this gives R_N(t) ≤ 1/(t+N)² ≤ 1/t², and |R_N′(t)| ≤ R_N(t)·(4N+2)/t ≤ (4N+2)/t³. So |4^N Λ_N| ≤ C·N·4^N, while s_N ≥ C(2N,N)² ≥ 16^N/(4N). So 4^N Λ_N / s_N → 0, and

  q_{N−1}/p_{N−1} = B_N/s_N = Y_N/(8 s_N) = λ(3) − 4^N Λ_N/(8 s_N) → λ(3).

The fraction equals 1/λ(3) = **8/(7ζ(3))**. ∎

## 5. Z2 = 12/(7ζ(3))

**The denominators** are the Domb numbers D_N = Σ_k C(N,k)² C(2k,k) C(2N−2k,N−k), with p_{N−1} = N!³ D_N / 2^N. Their recurrence is (n+1)³D_{n+1} = 2(2n+1)(5n²+5n+2)Dₙ − 64n³D_{n−1}, which also follows from the certificate below.

**The linear form.** C(2k,k)C(2N−2k,N−k) = 4^N (½)_k(½)_{N−k} / (k!(N−k)!), a product over half-integers. Together with C(N,k)², it gives cubes of factorials. So take

  R_N(t) = Π_{j=0}^{N−1} (t + j + ½) / Π_{i=0}^{N} (t+i)³.

Its triple-pole coefficients are α_k = (½)_k(½)_{N−k}/(k!(N−k)!)³, so N!² 4^N Σα_k = D_N. R_N decays like t^{−2N−3}, so the double-pole (β) and simple-pole (γ) coefficients each sum to 0. With Λ_N = Σ_{t∈½+ℕ} R_N(t):

  N!² 4^N Λ_N = 8 D_N λ(3) − Y_N,  Y_N = N!² 4^N (8 Σ α_k O₃(k) + 4 Σ β_k O₂(k) + 2 Σ γ_k O₁(k)) ∈ ℚ.

**Recurrence (certificate).** Let L S_N = 2(N+2)⁵S_{N+2} − (2N+3)(5N²+15N+12)S_{N+1} + 8(N+1)S_N. Then

  L R_N(t) = G(N,t+1) − G(N,t),  G = R_N(t) · (t−½) · P(N,t) / (t+N+1)³,
  P = −(12N³ + 26N²t + 36N² + 18Nt² + 53Nt + 33N + 4t³ + 18t² + 26t + 8).

Summing over t = ½, 3/2, … leaves G(∞) − G(½) = 0 − 0. So N!²4^NΛ_N obeys the Domb recurrence, and so does Y_N.

**Companion.** Set B_N = 2^N q_{N−1}/N!³. B₁ = 2 = Y₁/12 and B₂ = 18 = Y₂/12, so B_N = Y_N/12 for all N (checked for N ≤ 7 in `z2.py`).

**Smallness.** For t ≥ ½, (t+j+½)/(t+j+1) ≤ 1 gives R_N(t) ≤ 1/(t³ N!²). So N!²4^N|Λ_N| ≤ C·4^N, while D_N ≥ C(N,⌊N/2⌋)⁴ ≥ 16^N/(N+1)⁴. Hence

  q_{N−1}/p_{N−1} = Y_N/(12 D_N) = (2/3)λ(3) − N!²4^NΛ_N/(12 D_N) → (2/3)λ(3) = 7ζ(3)/12.

The fraction equals **12/(7ζ(3))**. ∎

## Checks
- **B:** `b/zeta3.b` checks both certificate identities as whole-number identities modulo the six largest primes below 2³¹, on a 30×30 grid in (N, u), with t = u/2 (`b/zeta3.out`: both "holds"). A negative control, with one coefficient changed, fails at 870 readings.
- **Python:** `read.py`, `ratfun2.py` (the linear forms are small), `cert1.py` and `z2.py` (the certificates and companions).
