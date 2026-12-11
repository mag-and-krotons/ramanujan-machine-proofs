import mpmath as mp
from math import comb
mp.mp.dps=50
def R(t,N):
    num=mp.mpf(1); den=mp.mpf(1)
    for j in range(N): num*= (t+mp.mpf(j)/2)**2
    for i in range(N+1): den*= (t+i)**2
    return num/den
def dR(t,N): return mp.diff(lambda x: R(x,N), t)
s=lambda N: sum(comb(N,k)**2*comb(2*k,N)**2 for k in range(N+1))
lam=mp.zeta(3)*7/8
for N in range(1,9):
    for lo in [mp.mpf(1)/2, -mp.mpf(N)/2+mp.mpf(1)/2 if N%2==0 else -mp.mpf(N)/2]:
        # sum over t = lo, lo+1, ... (half-integers)
        S=-mp.nsum(lambda m: dR(lo+m,N), [0,mp.inf])/2
        print(N,' start',lo,'  Lambda/s_N =',mp.nstr(S/s(N),15),'  Lambda =',mp.nstr(S,8))
