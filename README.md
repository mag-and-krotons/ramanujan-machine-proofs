# Proofs of 37 Ramanujan Machine conjectures

Proofs of 37 polynomial continued fractions listed as "new and unproven" on the
[Ramanujan Machine results page](https://ramanujanmachine.com/results/):

- the fraction for 1/(1 − log 2);
- all five mixed-zeta fractions;
- the nine unproven π² fractions (rows 3, 4, 6–12 of `Zeta2_Results.pdf`);
- all 22 Catalan fractions.

`proofs.pdf` gives the proofs. Two statements on the site carry typographical errors, corrected there: the third
mixed-zeta value is 2/(2ζ(5) − 2ζ(3) + 1), and the b_n of the sixth π² row is indexed from n = 0.

## Checking

Every identity in the proofs is checked by `b/rm.b`, a program in [B](https://github.com/mag-and-krotons/b) that uses
whole numbers only:

    b/bin/b b/rm.b rm && ./rm        # from a checkout of B; prints 37 lines ending "holds"

Each identity, cleared of denominators, is an integer polynomial of bounded degree; the program evaluates it at
enough integer points, modulo six primes near 2^31, to force it to vanish. `b/rmdata.b` holds the conjectures'
polynomials (written by `b/gen.py`); `b/rm.out` is the program's output.

The same identities are also checked symbolically with SymPy: `verify.py`, `verify_catalan.py`,
`verify_pi2_row4.py`, `verify_pi2_row11.py`, with outputs in the `.out` files and the Catalan gauge matrices in
`catalan_gauges.json`.

Abhijit Singh, ORCID 0009-0002-7161-1805.


## Challenge 3.1 (Ramanujan Challenge, arXiv:2607.09721, Section 3.1)

`challenge31/PROOF.md` proves that the integral of log x dy/y − log y dx/x along the A-polynomial curve of the knot 7₂, from α to β, equals 4π²/85. The integrand is an exact 11-term sum of dilogarithm differentials. The endpoint values π²/10 and 5π²/34 are proved by exact certificates of Abel five-term and two-term relations; the β endpoint carries the regular 17-gon (s + 1/s = 1 + 2cos(2π/17)). Check: `python3 challenge31/verify_certificate.py challenge31/alpha_certificate.json` (and `beta_certificate.json`).


## The two zeta(3) fractions: 8/(7 zeta(3)) and 12/(7 zeta(3))

`zeta3/PROOF.md` proves both. Each is a linear form summed over the half-integers t = 1/2, 3/2, ..., which read zeta(3) at the odd positions, 7 zeta(3)/8. For 8/(7 zeta(3)) the rational function is prod_{j<N} (t + j/2)^2 / prod_{i<=N} (t+i)^2, whose residues give s_N = sum C(N,k)^2 C(2k,N)^2. For 12/(7 zeta(3)) it is prod_{j<N} (t + j + 1/2) / prod_{i<=N} (t+i)^3, whose residues give the Domb numbers. A telescoping certificate gives each recurrence, the companion equals the fraction's own numerator sequence, and an elementary bound makes the form small. Both certificates are checked in B by `b/zeta3.b` (output `b/zeta3.out`).


## Challenge 3.2 (Ramanujan Challenge, arXiv:2607.09721, Section 3.2)

`challenge32/PROOF.md` proves gcd(d_n a_n, d_n b_n) = e^{o(n)} for Apéry's sequences, with d_n = lcm(1,...,n)^3. The gcd is split at the squares of the primes. Primes p with p·p <= n give at most n^{3s}. For the primes with p·p > n, each prime p is a clock on the steps n: it marks n exactly when n mod p is a zero of a or b read modulo p. The zero sets are mirror-symmetric, and no clock marks two consecutive steps. The sum over the frames at one step is a spread main part plus the single balance n^3(a_n b_{n-1} - a_{n-1} b_n) = 6 at that step. `challenge32/LAPSUM.md` proves, as a by-product, that b_0 + ... + b_{p-1} is congruent mod p to the square of [t^h](t^2+4t+2)^h, with h = (p-1)/2.
