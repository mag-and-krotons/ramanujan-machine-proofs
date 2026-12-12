# Whole-number form: for s < p <= n (s*s <= n < (s+1)^2), kappa = least k with p | t_k(n) = C(n,k)C(n+k,k).
# Check: p | b_{n mod p}  <=>  p | sum_{k<kappa} t_k(n)^2 ; and kappa-1 = min(r, p-1-r).
from math import comb, isqrt
import sympy as sp
b=[1,5]
for n in range(1,400): b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])//(n+1)**3)
bad=0; tot=0; kap_ok=0
for n in range(4,400):
    s=isqrt(n); t=[comb(n,k)*comb(n+k,k) for k in range(n+1)]
    for p in sp.primerange(s+1,n+1):
        r=n%p
        kappa=next(k for k in range(n+1) if t[k]%p==0)
        kap_ok+= (kappa-1==min(r,p-1-r))
        lhs= b[r]%p==0
        rhs= sum(x*x for x in t[:kappa])%p==0
        tot+=1; bad+= lhs!=rhs
print('pairs (n,p):',tot,'  kappa-1 == closure index:',kap_ok,'  p|b_r <=> p | sum_{k<kappa} t_k(n)^2 fails:',bad)
