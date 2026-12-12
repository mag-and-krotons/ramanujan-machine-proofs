import math, sympy as sp
from collections import Counter
N=20000
def bmod(p):
    b=[1,5%p]
    for n in range(1,p-1):
        b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])*pow((n+1)**3,-1,p)%p)
    return b[:p]
P=list(sp.primerange(5,N+1))
Z={p:frozenset(r for r,v in enumerate(bmod(p)) if v==0) for p in P}
cnt=Counter(); worst=[]
for n in range(10,N+1):
    lo=math.isqrt(n)
    k=sum(1 for p in P if lo<p<=n and (n%p) in Z[p])
    cnt[k]+=1
    if k>=5: worst.append(n)
print('remainder laps per n, n<=%d:'%N,sorted(cnt.items()),' n with >=5:',worst[:20])
