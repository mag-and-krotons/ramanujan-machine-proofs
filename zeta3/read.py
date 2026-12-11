from fractions import Fraction as Fr
from math import comb, factorial
def pq(a,b,N):
    p=[Fr(1),Fr(a(0))]; q=[Fr(0),Fr(1)]           # p_{-1}=1,p_0=a0 ; q_{-1}=0,q_0=1
    for n in range(1,N+1):
        p.append(a(n)*p[-1]+b(n)*p[-2]); q.append(a(n)*q[-1]+b(n)*q[-2])
    return p[1:],q[1:]
O=lambda n: sum(Fr(1,(2*j+1)**3) for j in range(n+1))     # odd positions 1,3,...,2n+1
for name,a,b,lam in [('Z1',lambda n:(2*n+1)*(3*n*(n+1)+1),lambda n:-n**6,Fr(1)),('Z2',lambda n:(2*n+1)*(5*n*(n+1)+2),lambda n:-16*n**6,Fr(16))]:
    p,q=pq(a,b,12)
    print(name)
    for n in range(8):
        d=q[n]-p[n]*O(n)          # what the odd partial sum leaves
        print(' n',n,' p',p[n],' p/n!^3',p[n]/factorial(n)**3, ' q/p-O(n)=',float(q[n]/p[n]-O(n)), ' d*denom-check', d)
