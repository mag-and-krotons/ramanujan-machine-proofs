"""pi^2 row 4 (24/pi^2): Franel numbers F_n, companion q_n = (1/4) sum_k C(n,k)^2 C(2k,n) c(n,k); symbolic certificates (i)-(iii), then exact checks on a range."""
import sympy as sp
from sympy import binomial as C, factorial as f, gamma
n, k = sp.symbols('n k', positive=True, integer=True)
# work with factorial forms valid on the support 0 <= n <= 2k, 0 <= k <= n
Bf = lambda N, K: f(N)**2/(f(K)**2*f(N-K)**2) * f(2*K)/(f(N)*f(2*K-N))
Gf = lambda N, K: (N+1)*(2*K-3*N-1)*f(N)**2/(f(K)**2*f(N-K)**2) * f(2*K+2)/(f(N+1)*f(2*K+1-N))
# (i) symbolic: L[B](n,k) - (G(n,k) - G(n,k-1)), divided by B(n,k), simplifies to 0
L = (n+1)**2*Bf(n+1,k) - (7*n**2+7*n+2)*Bf(n,k) - 8*n**2*Bf(n-1,k)
e1 = sp.simplify(sp.combsimp((L - (Gf(n,k) - Gf(n,k-1)))/Bf(n,k)))
print("(i) Franel certificate, symbolic:", e1 == 0)
# (ii) delta(n,k) - delta(n,k-1) = Dc(n,k) - Dc(n-1,k), Dc(n,k) = -(-1)^k/(k^2 C(n,k)), delta(n,k) = (-1)^k/(n^2 C(n-1,k))
Cf = lambda N, K: f(N)/(f(K)*f(N-K))
delta = lambda N, K: (-1)**K/(N**2*Cf(N-1, K))
Dc = lambda N, K: -(-1)**K/(K**2*Cf(N, K))
e2 = sp.simplify(sp.combsimp((delta(n,k) - delta(n,k-1) - (Dc(n,k) - Dc(n-1,k)))*(-1)**k*Cf(n,k)))
print("(ii) delta step in k, symbolic:", e2 == 0, " (base k = 0: c(n,0)-c(n-1,0) = 1/n^2 = delta(n,0))")
# (iii) find H with  -G(n,k-1) Dc(n,k) + (n+1)^2 B(n+1,k) delta(n+1,k) + 8 n^2 B(n-1,k) delta(n,k) = H(n,k) - H(n,k-1)
t = -Gf(n,k-1)*Dc(n,k) + (n+1)**2*Bf(n+1,k)*delta(n+1,k) + 8*n**2*Bf(n-1,k)*delta(n,k)
from sympy.concrete.gosper import gosper_term
gt = gosper_term(sp.combsimp(t), k)
print("(iii) Gosper term exists:", gt is not None)
if gt is not None:
    Hk = sp.combsimp(gt*t)            # H(n,k-1) = gt(k) t(k) in sympy's convention: sum_{j<k} t(j) = gt(k) t(k)
    # check H(k) - H(k-1) = t(k) with H(k) := Hk.subs(k, k+1)
    e3 = sp.simplify(sp.combsimp((Hk.subs(k, k+1) - Hk - t)/t))
    print("    H(n,k+1)-H(n,k) relation, symbolic:", e3 == 0)
    print("    H(n,k) =", sp.simplify(sp.combsimp(Hk.subs(k, k+1))))
import sympy as sp
from fractions import Fraction as Fr
from math import comb
def c(N, K): return sum(Fr(1, j*j) for j in range(1, N+1)) - sum(Fr((-1)**m, m*m*comb(N, m)) for m in range(1, min(K, N)+1))
def q(N): return sum(comb(N,K)**2*comb(2*K,N)*c(N,K) for K in range(0, N+1))/4
def Fr_(N): return sum(comb(N,K)**3 for K in range(0, N+1))
ok_delta = all(c(N,K) - c(N-1,K) == Fr((-1)**K, N*N*comb(N-1,K)) for N in range(1, 40) for K in range(0, N))
print("(ii) c(n,k) - c(n-1,k) = (-1)^k/(n^2 C(n-1,k)) for 1<=n<40, 0<=k<n:", ok_delta)
ok_rec = all((N+1)**2*q(N+1) == (7*N*N+7*N+2)*q(N) + 8*N*N*q(N-1) for N in range(1, 60))
print("(iii) companion q_n obeys the Franel recurrence for 1<=n<60:", ok_rec, "; q_0 =", q(0), ", q_1 =", q(1))
