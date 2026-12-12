# Apéry's numbers summed around one closed lap

**Setting.** b_r = Σ_k C(r,k)² C(r+k,k)² are Apéry's numbers. Let p ≥ 5 be prime and h = (p−1)/2.

**Theorem.**

  b₀ + b₁ + ⋯ + b_{p−1} ≡ c² (mod p),  where c = [t^h] (t² + 4t + 2)^h.

**Proof.**

1. **The sum becomes a sum of lap sums.**
   - Write C(r,k)C(r+k,k) = C(2k,k)·C(r+k, 2k).
   - For h < k < p, C(2k,k) ≡ 0. For k ≤ h, the terms with r + k ≥ p have C(r+k, 2k) ≡ 0 by Lucas' theorem, because the lower digit r+k−p is less than 2k.

   Hence

   Σ_{r<p} b_r ≡ Σ_{k≤h} C(2k,k)² S(2k),  where S(m) = Σ_{j=0}^{p−1} C(j,m)².

2. **The mirror evaluates each lap sum.**
   - On the lap, C(p−1−a, m) ≡ (−1)^m C(a+m, m).
   - Terms with a + m ≥ p vanish (Lucas again).
   - With m′ = p − 1 − m, the same mirror gives C(m+a, a) ≡ (−1)^a C(m′, a).

   So

   S(m) ≡ Σ_{a=0}^{m′} C(m′, a)² = C(2m′, m′).

3. **Moving to the half lap.**
   - For n ≤ h, C(2n,n) ≡ (−4)^n C(h,n), because h ≡ −½.
   - 16^h = 4^{p−1} ≡ 1.

   With m = 2k and i = h − k:

   Σ_{r<p} b_r ≡ Σ_i C(2h−2i, h−i)² C(4i, 2i) ≡ Σ_i C(h,i)² C(h,2i).

4. **The same reduction applied to c.** Expanding the trinomial and using C(2a,a) ≡ (−4)^a C(h,a):

   c = Σ_a C(h,2a) C(2a,a) 4^{h−2a} 2^a ≡ Σ_a C(h,a) C(h,2a) (−½)^a.

5. **Squaring at the half point.**
   - Since h ≡ −½, the two sums in 3 and 4 are, mod p, the truncations of ₃F₂(¼, ½, ¾; 1, 1; w) at w = 1 and of ₂F₁(¼, ¾; 1; z) at z = ½.
   - Clausen's identity reads ₂F₁(s, 1−s; 1; z)² = ₃F₂(½, s, 1−s; 1, 1; 4z(1−z)). Take s = ¼.
   - Both truncations are polynomials of degree < p whose coefficients vanish mod p past h/2. So the identity holds for them as polynomials mod p, and can be evaluated at z = ½, where 4z(1−z) = 1.

   Hence (Σ_a C(h,a)C(h,2a)(−½)^a)² ≡ Σ_i C(h,i)² C(h,2i), and so Σ b_r ≡ c². ∎

**Reading c.** c ≡ −Σ_x (x³ + 4x² + 2x | p) counts the points of the curve y² = x³ + 4x² + 2x on the lap. That curve's multiplications by √−2 give the familiar values:
- c ≡ 0 when −2 is not a square, that is, when p ≡ 5 or 7 (mod 8);
- c ≡ ±2x when p = x² + 2y².

This gives the observed law: the whole-lap sum is 0, or 4x².

**Checks.**
- Each link (1)–(5) holds exactly on all 301 laps below 2000 (`lapproof.py`).
- The law 0 / 4x² holds on all 428 laps below 3000 (`lapsum.py`).
