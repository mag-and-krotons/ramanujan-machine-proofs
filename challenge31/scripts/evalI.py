import pickle, itertools, sympy as sp, mpmath as mp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
mp.mp.dps=40
M,u=sp.symbols('M u')
tup,cols,target,pairs,free=pickle.load(open('wedge.pkl','rb'))
names,keep,vecs=pickle.load(open('vecs.pkl','rb'))
V={nm:sp.lambdify((M,u),sp.Matrix(sp.sympify(v)),'mpmath') for nm,v in zip(names,vecs)}
phi=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0]); PP=sp.Poly(phi,u)
cs=[sp.lambdify(M,c,'mpmath') for c in PP.all_coeffs()]
al=mp.mpf('0.3492685047999961252083350312788495684847'); be=mp.mpf('0.4068130813367897623840114288734166034218')
def ubr(x, u0): 
    return mp.findroot(lambda t: mp.polyval([c(x) for c in cs],t), u0)
def br(a,b,x,uu):
    A=V[a](x,uu); B=V[b](x,uu); return A[0]*B[1]-A[1]*B[0]
def zof(T,x,uu):
    i,j,k,l=T
    return br(i,j,x,uu)*br(k,l,x,uu)/(br(i,k,x,uu)*br(j,l,x,uu))
def Lr(z):
    z=mp.mpf(z); return mp.re(mp.polylog(2,z)) + mp.log(abs(z))*mp.log(abs(1-z))/2
# particular solution
n=len(tup)
A=DomainMatrix([[QQ(cols[t][r].numerator,cols[t][r].denominator) for t in range(n)] for r in range(len(pairs))],(len(pairs),n),QQ)
b=[QQ(x.numerator,x.denominator) for x in target]
Ab=A.hstack(DomainMatrix([[x] for x in b],(len(pairs),1),QQ)).rref()[0].to_Matrix()
sol={}
for row in Ab.tolist():
    nz=[i for i,x in enumerate(row[:n]) if x!=0]
    if nz: sol[nz[0]]=row[n]
sol={t:c for t,c in sol.items() if c!=0}
print('terms in particular solution:', len(sol))
# sample path for sign changes of brackets
xs=[al+(be-al)*k/400 for k in range(401)]
us=[]; u0=mp.mpf('-2.92932818508')
for x in xs: u0=ubr(x,u0); us.append(u0)
vs=sorted(set(sum([list(T) for T in tup],[])), key=lambda s: names.index(s))
bad=set()
for a,b2 in itertools.combinations(vs,2):
    vals=[br(a,b2,x,uu) for x,uu in zip(xs,us)]
    if any(vals[i]*vals[i+1]<=0 for i in range(len(vals)-1)): bad.add((a,b2))
print('brackets changing sign on path:', bad)
uA,uB=us[0],us[-1]
I = 2*sum(mp.mpf(sp.Rational(c).p)/sp.Rational(c).q*(Lr(zof(T,be,uB))-Lr(zof(T,al,uA))) for t,c in sol.items() for T in [tup[t]])
print('formula  I =', I)
print('4pi^2/85   =', 4*mp.pi**2/85)
# direct numerical integral of log x dy/y - log y dx/x
fL=sp.lambdify((M,u),sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[1]),'mpmath')
def integrand(x):
    uu=ubr(x, mp.mpf('-2.91')); y=lambda t: 1/fL(t, ubr(t,uu))
    yv=y(x); dy=mp.diff(y,x)
    return mp.log(x)*dy/yv - mp.log(yv)/x
mp.mp.dps=25
print('direct integral =', mp.quad(integrand,[al,be]))
pickle.dump({tup[t]:str(c) for t,c in sol.items()},open('solution.pkl','wb'))
