# Cusp-lift vectors from prefixes of Riley's word; brackets; numeric search for x^y = sum c_T z_T^(1-z_T)
import pickle, itertools, sympy as sp, mpmath as mp
mp.mp.dps = 60
M,u = sp.symbols('M u')
phi = sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0])
p,q = 11,9
eps = [(-1)**((i*q)//p) for i in range(1,p)]
A = sp.Matrix([[M,1],[0,1/M]]); B = sp.Matrix([[M,0],[-u,1/M]])
letters=[]
for i,e in enumerate(eps):
    letters.append(('b' if i%2==0 else 'a', e))
e1 = sp.Matrix([1,0]); v1 = sp.Matrix([1/M-M, u])
mat = {('a',1):A,('a',-1):A.inv(),('b',1):B,('b',-1):B.inv()}
pref=[sp.eye(2)]
for l in letters: pref.append((pref[-1]*mat[l]).applyfunc(sp.expand))
vecs=[]; names=[]
for k,P in enumerate(pref):
    for nm,v in (('e',e1),('f',v1)):
        vecs.append((P*v).applyfunc(sp.expand)); names.append(f'{nm}{k}')
# numeric points on curve
import random
random.seed(1)
phiP = sp.Poly(phi,u)
pts=[]
while len(pts)<40:
    Mv = mp.mpc(random.uniform(0.2,1.5), random.uniform(-1,1))
    cs = [mp.mpc(complex(c.subs(M,sp.Float(str(Mv.real),60)+sp.I*sp.Float(str(Mv.imag),60)).evalf(60))) for c in phiP.all_coeffs()]
    for r in mp.polyroots(cs, maxsteps=200, extraprec=200):
        pts.append((Mv,r))
pts=pts[:40]
f_lam = [sp.lambdify((M,u), v, 'mpmath') for v in vecs]
def det(a,b): return a[0]*b[1]-a[1]*b[0]
V = [[ [complex_ for complex_ in f(Mv,uv)] for f in f_lam] for (Mv,uv) in pts]
n=len(vecs)
# drop vectors proportional to an earlier one (bracket ~0 at all points)
keep=[]
for i in range(n):
    ok=True
    for j in keep:
        if all(abs(det(V[t][i],V[t][j]))<mp.mpf(10)**-40*(1+abs(V[t][i][0])+abs(V[t][i][1]))*(1+abs(V[t][j][0])+abs(V[t][j][1])) for t in range(len(pts))): ok=False;break
    if ok: keep.append(i)
print('distinct vectors:', [names[i] for i in keep])
pickle.dump((names,keep,[str(v) for v in vecs]),open('vecs.pkl','wb'))
