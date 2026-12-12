import sympy as sp, itertools, math, random
from sympy.ntheory.modular import crt
from collections import Counter
def bmod(p):
    b=[1,5%p]
    for n in range(1,p-1):
        b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])*pow((n+1)**3,-1,p)%p)
    return b[:p]
# What-if B: laps up to 20000
Zs={}; cnt=Counter()
for p in sp.primerange(5,20000):
    Zs[p]=[r for r,v in enumerate(bmod(p)) if v==0]; cnt[len(Zs[p])]+=1
print('B: |Z_p| over',sum(cnt.values()),'laps up to 20000:',sorted(cnt.items()),' mean',sum(k*v for k,v in cnt.items())/sum(cnt.values()))
# What-if A: force one n onto zeros of t laps of size ~X, smallest such n vs the window X^2
random.seed(2)
for X in [1000,5000,15000]:
    laps=[p for p in sp.primerange(X,int(1.2*X)) if Zs.get(p)]
    for t in [2,3,4,5]:
        best=[]
        for _ in range(200):
            P=random.sample(laps,t); zs=[random.choice(Zs[p]) for p in P]
            n,M=crt(P,zs); best.append(int(n)/X**2)
        best.sort()
        print('A: laps ~%d, standing on %d zeros at once: smallest n / X^2  median %.3g  min %.3g'%(X,t,best[len(best)//2],best[0]))
