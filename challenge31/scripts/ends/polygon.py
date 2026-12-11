# The 17-gon inside the beta field: eps = 2cos(2pi/17) written in Q(t), t = s + 1/s; then all chord cross-ratios.
import pickle, itertools, mpmath as mp, sympy as sp
from fractions import Fraction as Fr
from field import Field
mp.mp.dps=80
co=[int(c) for c in sp.Poly(sp.sympify('s**16 - 7*s**15 + 22*s**14 - 48*s**13 + 87*s**12 - 133*s**11 + 178*s**10 - 211*s**9 + 223*s**8 - 211*s**7 + 178*s**6 - 133*s**5 + 87*s**4 - 48*s**3 + 22*s**2 - 7*s + 1'),sp.symbols('s')).all_coeffs()]
F=Field(co); n=F.n; one=F.one()
s0=mp.findroot(lambda x: mp.polyval(co,x), mp.mpf('0.406813081337'))
t0=s0+1/s0
# which 2cos(2 pi k/17) is a polynomial in t (whole-number laps): find k and rational coefficients
best=None
for k in range(1,9):
    e=2*mp.cos(2*mp.pi*k/17)
    rel=mp.pslq([e]+[t0**j for j in range(8)],maxcoeff=10**8,maxsteps=10**6)
    if rel and rel[0]!=0:
        best=(k,rel); break
k,rel=best
print('eps = 2cos(2pi*%d/17) as polynomial in t, relation:'%k, rel)
# eps = -(sum rel[j+1] t^j)/rel[0]   in F
s_=tuple(Fr(1) if i==1 else Fr(0) for i in range(n)); t=tuple(a+b for a,b in zip(s_,F.inv(s_)))
tp=[one]
for j in range(1,8): tp.append(F.mul(tp[-1],t))
eps=tuple(Fr(0) for _ in range(n))
for j in range(8):
    cf=Fr(-rel[j+1],rel[0]); eps=tuple(a+cf*b for a,b in zip(eps,tp[j]))
# exact check: eps satisfies the 17-gon minimal polynomial  x^8+x^7-7x^6-6x^5+15x^4+10x^3-10x^2-4x+1
mp_=[1,1,-7,-6,15,10,-10,-4,1]; acc=tuple(Fr(0) for _ in range(n)); p=one
for c in reversed(mp_): acc=tuple(a+c*b for a,b in zip(acc,p)); p=F.mul(p,eps)
print('17-gon polynomial at eps is exactly zero:', all(c==0 for c in acc))
# cos(pi/17) = -cos(16 pi/17) ; with eps_j = 2cos(2pi j k/17) via Chebyshev: e_{m+1} = eps*e_m - e_{m-1}
E=[tuple(Fr(2) if i==0 else Fr(0) for i in range(n)), eps]
for m in range(2,18): E.append(tuple(a-b for a,b in zip(F.mul(eps,E[-1]),E[-2])))
# chord r_a = sin(a*phi)/sin(phi) where phi = pi*k'/17 ; with e_m = 2cos(m*theta), theta=2pi k/17:
# sin(a x)/sin x for x = theta/2 : U_{a-1}(cos x) ; work instead with ratios via e: sin^2(a x)/sin^2(x) = (2-e_a)/(2-e_1)
two=tuple(Fr(2) if i==0 else Fr(0) for i in range(n))
q=[None]+[tuple(a-b for a,b in zip(two,E[a])) for a in range(1,17)]    # 2 - 2cos(a theta) = 4 sin^2(a theta/2)
iq1=F.inv(q[1])
R2=[None]+[F.mul(q[a],iq1) for a in range(1,17)]     # squared chord ratios, in K+
# squared cross-ratio is in K+ ; the cross-ratio itself = r_{j-i} r_{l-k}/(r_{k-i} r_{l-j}) needs square roots: use
# chord ratio r_a = sin(a x)/sin(x) = U_{a-1}(cos x), cos x = cos(theta/2) = +-sqrt((2+eps)/4): x = pi k/17 -> cos(pi k/17) = -cos(pi(17-k)/17)... 
# cos(pi k/17) = (-1)^k cos(pi k ... ) : use cos(pi k/17) = -cos(2pi*(17-k)/34)... simpler: cos(pi k/17) = -T where T=cos(2pi*(k*9 mod 17)/17)? 2*9=18=1 mod 17 -> pi k/17 = 2pi*(9k)/17 - pi*k  -> cos(pi k/17) = (-1)^k cos(2pi*9k/17)
sgn=(-1)**k
c_half=tuple(Fr(sgn,2)*a for a in E[9])     # cos(theta/2) = (-1)^k * e_9/2
U=[tuple(Fr(0) for _ in range(n)), one]     # U_{-1}=0, U_0=1 ; U_{m+1}=2c U_m - U_{m-1}
for m in range(1,17): U.append(tuple(2*a-b for a,b in zip(F.mul(c_half,U[-1]),U[-2])))
r=[None]+[U[a] for a in range(1,17)]           # r_a = sin(a x)/sin x = U_{a-1}(cos x)
for a in range(1,17): assert F.mul(r[a],r[a])==R2[a], a
print('chord ratios r_a = sin(a pi k/17)/sin(pi k/17) built exactly; r_a^2 matches (2-e_a)/(2-e_1)')
pts=range(17); X=[]
for i,j,kk,l in itertools.combinations(pts,4):
    x=F.mul(F.mul(r[j-i],r[l-kk]),F.inv(F.mul(r[kk-i],r[l-j])))
    y=F.mul(F.mul(r[l-i],r[j-kk] if j>kk else r[kk-j]),F.inv(F.mul(r[kk-i],r[l-j])))
    if F.sub(one,x)!=y: raise SystemExit('Ptolemy fails at %s'%((i,j,kk,l),))
    X.append(x)
print('Ptolemy [ik][jl]=[ij][kl]+[il][jk] holds exactly for all',len(X),'quadruples')
pickle.dump((co,X),open('beta_polygon.pkl','wb'))
