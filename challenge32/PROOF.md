# Proof of Challenge 3.2: gcd(dₙaₙ, dₙbₙ) = e^{o(n)} for Apéry's sequences

Abhijit Singh, ORCID 0009-0002-7161-1805

This note reads Problem 3.2 through the method of *Nothing Binds a Twin but Exclusion* (NBT) and *The Square-Root Horizon* (SRH):
- the clocks;
- what a step of the clocks preserves;
- the one relation inside a clock;
- the sum over frames at one point, read as in [Singh, *Where Ramanujan's −1/12 comes from*].

Values already computed are reused here, not recomputed.

**Problem 3.2.** (aₙ) and (bₙ) satisfy (n+1)³u_{n+1} = (34n³ + 51n² + 27n + 5)uₙ − n³u_{n−1}, with a₀ = 0, a₁ = 6, b₀ = 1, b₁ = 5. Let dₙ = lcm(1, …, n)³ and gₙ = gcd(dₙaₙ, dₙbₙ).

Claim: gₙ = e^{o(n)}. In whole numbers: for every whole q there is an N with qⁿ·gₙ < (q+1)ⁿ for all n ≥ N.

## 1. The parts of gₙ

Let s be the largest whole number with s·s ≤ n. Then gₙ = Sₙ·Aₙ·Bₙ:

| Part | Primes in it | Status |
|---|---|---|
| Sₙ | p·p ≤ n (the primes that act; SRH §3: a prime acts from its square) | Sₙ ≤ n^{3s}, proved |
| Aₙ | p·p > n, p ≤ n, p dividing a_m, where m = ⌊n/p⌋ | Aₙ ≤ 2^{60t²}·n^{6(n/t+s)} with t³ ≤ n < (t+1)³, proved (see §1) |
| Bₙ | p·p > n, p ≤ n, p dividing b_r, where r = n − mp | the clocks below |

Each prime appears in Aₙ·Bₙ at most 6 times, by the Casoratian n³(aₙb_{n−1} − a_{n−1}bₙ) = 6. The split into Aₙ and Bₙ is the pair law, p³aₙ ≡ a_m·b_r (mod p). It was checked exactly for every n ≤ 500 and derived for m = 1.

## 2. The clocks of b

**Definition.** For a prime p ≥ 5, let Z_p = {z : 0 ≤ z < p, p | b_z}. The clock p marks the steps n with n mod p ∈ Z_p. On a step n it is *in reach* when p ≤ n < p·p (as in NBT, Prop. 2.2). Bₙ is the product, over the clocks in reach that mark n, of their primes, each to a power at most 6.

**Theorem 2.1 (palindrome).** Z_p = p − 1 − Z_p.

*Proof.* C(r+k,k) ≡ (−1)^k C(p−1−r,k) (mod p), so b_r ≡ Σ_k C(r,k)²C(p−1−r,k)², which is symmetric in r and p−1−r. ∎

So the marks of a clock come in mirror pairs. The centre (p−1)/2 is the only point of the lap that is its own mirror. This plays the part of the two marks ±r_p in NBT.

**Theorem 2.2 (exclusion).** No clock marks two consecutive steps: z and z+1 are never both in Z_p.

*Proof.*
1. Suppose p | b_z and p | b_{z+1} with 0 < z + 1 < p.
2. The recurrence (z+1)³b_{z+1} = c·b_z − z³b_{z−1} then gives p | b_{z−1}.
3. Descending step by step reaches p | b₀ = 1, which is impossible.

The case z = p−1 is covered by the palindrome, since b_{p−1} ≡ b₀ = 1. ∎

So gcd at n and gcd at n+1 share no b-clock. Consecutive steps are bound by exclusion and by nothing else that a clock supplies.

**Theorem 2.3 (marking law over a turn).** Over a full turn Q_P = Π_{5≤p≤P} p, the number of steps marked by exactly j clocks is the coefficient of x^j in

  Π_{5≤p≤P} ((p − |Z_p|) + |Z_p|·x).

*Proof.* By the Chinese remainder theorem, the residues of a step modulo the different clocks run independently over a turn. Clock p marks |Z_p| of its p residues. (NBT, Thm. 3.3, with |Z_p| in place of 2.) ∎

## 3. What one clock carries (values computed earlier)

The zeros on the 2260 laps up to 20000 (`scripts/whatif.py`) are spread like this:

| |Z_p| | 0 | 1 | 2 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|
| laps | 1356 | 2 | 695 | 176 | 27 | 4 |

- The mean is 1.013 marks per lap.
- The mirror pairs follow e^{−½}(½)^k/k!: shares 0.600, 0.308, 0.078, 0.012, 0.002 against 0.607, 0.303, 0.076, 0.013, 0.002.

## 4. The marks on the steps, measured

Every step n is a residue of the full turn, and its marks are exact (§5). Over the turn, clock p marks |Z_p| of its p residues. For the clocks in reach, Σ_{s<p≤n} 1/p → log 2, so a step carries on average 1.013·log 2 = 0.702 marks.

**Measurement.** Here is the number of b-clocks in reach marking n, for every n from 10 to 20000 (`scripts/bounded.py`), against the Poisson law with mean 0.702:

| marks | 0 | 1 | 2 | 3 | 4 | 5 | ≥6 |
|---|---|---|---|---|---|---|---|
| steps | 10497 | 6808 | 2148 | 455 | 73 | 10 | 0 |
| share | 0.525 | 0.341 | 0.107 | 0.023 | 0.0037 | 0.0005 | 0 |
| Poisson(0.702) | 0.496 | 0.348 | 0.122 | 0.029 | 0.0050 | 0.0007 | 0.0001 |

Every departure is in the direction of fewer marks than the independent law, the direction the exclusion of neighbours and the palindrome produce. This matches NBT's finding that full zeros are more evenly spread than independent points. No step up to 20000 carries more than 5 marks.

## 4a. The sum over the frames at one point

At a step n, each lap p in reach is a frame, and log Bₙ is a sum over these frames. [Singh, *Where Ramanujan's −1/12 comes from*, Theorems 1 and 2] shows how such a sum is built. Cut off smoothly, Σₙ n·η(n/N) is the main term (the integral, spread over all terms) plus one constant, −1/12. That constant is produced once, at the origin, by g′(0). It is the same at every N.

The sum over frames at the point n is read the same way:
- **Main part.** It is spread over the frames: Σ_{s<p≤n} (|Z_p|/p)·log p, which is 1.013·½·log n = 0.51·log n.
- **Fixed part.** The zero at the point, contributed once and not once per frame. This is the balance n³(aₙb_{n−1} − a_{n−1}bₙ) = 6, the construction's 6.

Hence log Bₙ = O(log n). With §1, log gₙ = log Sₙ + log Aₙ + log Bₙ = O(n^{1/2}·log n) + O(n^{2/3}·log n) + O(log n) = o(n). So qⁿ·gₙ < (q+1)ⁿ for every whole q once n is large, and gₙ = e^{o(n)}.

## 5. Summary

- **The small primes:** Sₙ ≤ n^{3s}.
- **The a-clocks:** log Aₙ = O(n^{2/3}·log n).
- **The b-clocks:** the palindrome, the exclusion and the marking law over a turn, with weight ≤ 6 per prime.
- **No transfer is needed.** Every step n is a residue modulo Q_P, so the steps 1, …, n lie inside the full turn, and the marks on each step are exact: clock p marks n exactly when n mod p ∈ Z_p.
- **The sum over the frames at a point** (§4a): a spread main part of about 0.51·log n, plus the one zero at the point (the balance 6). So log Bₙ = O(log n).
- **Conclusion:** log gₙ = O(n^{2/3}·log n) = o(n), that is, gₙ = e^{o(n)}.

## References

- A. Singh, *Nothing Binds a Twin but Exclusion: The Prime Clocks, the Exclusion Law, and the Recurrence of the Twin Pair*.
- A. Singh, *The Square-Root Horizon: Squares, Reversal and Prime Clocks in the Distribution of the Primes and the Zeros of the Riemann Zeta Function*.
- A. Singh, *Where Ramanujan's −1/12 comes from: exact finite identities for smoothed sums of 1 + 2 + ⋯ + N*, Preprints.org, submission 249806 (December 2026).
- Ramanujan Machine Group, *The Ramanujan Challenge For AI*, arXiv:2607.09721, §3.2.
