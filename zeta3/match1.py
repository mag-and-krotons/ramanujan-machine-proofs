import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
t=sp.symbols('t')
def Yp(N):
    R=sp.prod([(t+sp.Rational(j,2))**2 for j in range(N)])/sp.prod([(t+i)**2 for i in range(N+1)])
    al=[];be=[]
    for k in range(N+1):
        g=sp.cancel(R*(t+k)**2)
        al.append(sp.Rational(g.subs(t,-k))); be.append(sp.Rational(sp.diff(g,t).subs(t,-k)))
    O=lambda k,r: sum(sp.Rational(1,(2*m+1)**r) for m in range(k))
    assert sum(be)==0
    s=sum(comb(N,k)**2*comb(2*k,N)**2 for k in range(N+1))
    assert sum(al)*4**N==s
    return 4**N*(8*sum(a*O(k,3) for k,a in enumerate(al))+2*sum(b*O(k,2) for k,b in enumerate(be))), s
def pq(a,b,M):
    p=[Fr(1),Fr(a(0))]; q=[Fr(0),Fr(1)]
    for n in range(1,M+1): p.append(a(n)*p[-1]+b(n)*p[-2]); q.append(a(n)*q[-1]+b(n)*q[-2])
    return p[1:],q[1:]
p,q=pq(lambda n:(2*n+1)*(3*n*(n+1)+1),lambda n:-n**6,10)
for N in range(1,8):
    Y,s=Yp(N); BN=sp.Rational(4**N)*sp.Rational(q[N-1].numerator,q[N-1].denominator)/factorial(N)**3
    print(N,' Y/8 =',Y/8,'  B_N =',BN,'  equal:',Y/8==BN)
