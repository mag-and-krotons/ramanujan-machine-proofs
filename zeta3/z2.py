import sympy as sp
from fractions import Fraction as Fr
from math import comb, factorial
t,N=sp.symbols('t N')
# --- certificate: 2(N+2)^5 R_{N+2} - (2N+3)(5N^2+15N+12) R_{N+1} + 8(N+1) R_N = G(t+1)-G(t)
r1=(t+N+sp.Rational(1,2))/(t+N+1)**3
r2=r1*(t+N+sp.Rational(3,2))/(t+N+2)**3
sh=(t+N+sp.Rational(1,2))/(t+sp.Rational(1,2))*t**3/(t+N+1)**3
Lop=2*(N+2)**5*r2-(2*N+3)*(5*N**2+15*N+12)*r1+8*(N+1)
found=None
for d in range(0,9):
    cs=sp.symbols('c0:%d'%(d+1)); P=sum(c*t**i for i,c in enumerate(cs))
    W=(t-sp.Rational(1,2))*P/(t+N+1)**3
    num=sp.numer(sp.together(W.subs(t,t+1)*sh-W-Lop))
    sol=sp.solve(sp.Poly(sp.expand(num),t).coeffs(),cs,dict=True)
    if sol: found=sp.factor(P.subs(sol[0])); print('certificate degree',d,': P =',found); break
print('none' if found is None else '')
# --- companion and match with the continued fraction
def Y(Nv):
    R=sp.prod([(t+j+sp.Rational(1,2)) for j in range(Nv)])/sp.prod([(t+i)**3 for i in range(Nv+1)])
    co={1:[],2:[],3:[]}
    for k in range(Nv+1):
        g=sp.cancel(R*(t+k)**3)
        co[3].append(sp.Rational(g.subs(t,-k))); co[2].append(sp.Rational(sp.diff(g,t).subs(t,-k))); co[1].append(sp.Rational(sp.diff(g,t,2).subs(t,-k)/2))
    assert sum(co[1])==0 and sum(co[2])==0
    O=lambda k,r: sum(sp.Rational(1,(2*m+1)**r) for m in range(k))
    D=sum(comb(Nv,k)**2*comb(2*k,k)*comb(2*Nv-2*k,Nv-k) for k in range(Nv+1))
    sc=factorial(Nv)**2*4**Nv
    assert sum(co[3])*sc==D
    # sum_{t=1/2,3/2,..} 1/(t+k)^r = 2^r (lam_r - O(k,r));  simple poles: sum gamma_k * (-2 O(k,1))... use H-type finite part
    Yr=sc*(8*sum(a*O(k,3) for k,a in enumerate(co[3]))+4*sum(b*O(k,2) for k,b in enumerate(co[2]))+2*sum(c*O(k,1) for k,c in enumerate(co[1])))
    return Yr, D
def pq(a,b,M):
    p=[Fr(1),Fr(a(0))]; q=[Fr(0),Fr(1)]
    for n in range(1,M+1): p.append(a(n)*p[-1]+b(n)*p[-2]); q.append(a(n)*q[-1]+b(n)*q[-2])
    return p[1:],q[1:]
p,q=pq(lambda n:(2*n+1)*(5*n*(n+1)+2),lambda n:-16*n**6,10)
for Nv in range(1,8):
    Yv,D=Y(Nv)
    assert p[Nv-1]==Fr(factorial(Nv)**3*D,2**Nv)
    BN=sp.Rational(2**Nv)*sp.Rational(q[Nv-1].numerator,q[Nv-1].denominator)/factorial(Nv)**3
    print(Nv,' Y/12 =',Yv/12,'  B_N =',BN,'  equal:',Yv/12==BN)
