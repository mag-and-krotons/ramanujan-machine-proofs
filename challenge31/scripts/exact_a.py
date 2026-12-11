# Exact check: x^y = sum c_T z_T^(1-z_T) in Lambda^2(K*) (x) Q, K = function field of Riley's curve phi(M,u)=0.
import pickle, itertools, random, sympy as sp, mpmath as mp
from fractions import Fraction
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
M,u=sp.symbols('M u')
phi=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0]); PP=sp.Poly(phi,u,domain=QQ.frac_field(M))
Lr=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[1])
names,keep,vecs=pickle.load(open('vecs.pkl','rb'))
V={nm:sp.Matrix(sp.sympify(v)) for nm,v in zip(names,vecs)}
sol={T:Fraction(c) for T,c in pickle.load(open('solution.pkl','rb')).items()}
vs=sorted({v for T in sol for v in T}, key=names.index)
br={ (a,b): sp.together(V[a][0]*V[b][1]-V[a][1]*V[b][0]) for a,b in itertools.combinations(vs,2)}
# generators: irreducible factors over Q of numerators/denominators, as polynomials in M,u
fac={}
def addfac(expr):
    n,d=sp.fraction(sp.together(expr)); out={}
    for part,sgn in ((n,1),(d,-1)):
        c,fl=sp.factor_list(sp.expand(part),M,u)
        for f,e in fl:
            key=sp.srepr(sp.expand(f)) ; fac.setdefault(key,sp.expand(f)); out[key]=out.get(key,0)+sgn*e
    return out
G={'x':addfac(M), 'L':addfac(Lr)}
for k,v in br.items(): G[k]=addfac(v)
keys=list(fac); print('irreducible factors:', len(keys))
for k in keys: 
    if sp.rem(sp.Poly(fac[k],u),sp.Poly(phi,u))==0: print('factor vanishing on curve!', fac[k])
# multiplicative relations among factors on the curve: numeric detection, then exact verification
mp.mp.dps=50; random.seed(3); pts=[]
cs=[sp.lambdify(M,c,'mpmath') for c in sp.Poly(phi,u).all_coeffs()]
while len(pts)<3*len(keys):
    Mv=mp.mpc(random.uniform(0.3,1.6),random.uniform(-0.8,0.8))
    for r in mp.polyroots([c(Mv) for c in cs],maxsteps=300,extraprec=300): pts.append((Mv,r))
fl=[sp.lambdify((M,u),fac[k],'mpmath') for k in keys]
A=mp.matrix([[mp.log(abs(f(a,b))) for f in fl]+[1] for a,b in pts])
U,S,Vt=mp.svd_r(A)
null=[i for i in range(len(S)) if S[i]<mp.mpf(10)**-30]
print('relations among factors:', len(null))
pickle.dump((keys,[str(fac[k]) for k in keys],G,sol,vs),open('exact_a.pkl','wb'))
