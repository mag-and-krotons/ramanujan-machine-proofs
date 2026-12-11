# Units of Q(s) from whole numbers: elements of Z[s] with integer norm +-1; a basis of their exponent lattice.
import sys, pickle, itertools, math, numpy as np, mpmath as mp, sympy as sp
from fractions import Fraction as Fr
from field import Field
end=sys.argv[1]; C=int(sys.argv[2]); D=int(sys.argv[3])
pol={'alpha':'s**12 - 3*s**11 + 4*s**10 - 5*s**9 + 6*s**8 - 7*s**7 + 7*s**6 - 7*s**5 + 6*s**4 - 5*s**3 + 4*s**2 - 3*s + 1',
     'beta':'s**16 - 7*s**15 + 22*s**14 - 48*s**13 + 87*s**12 - 133*s**11 + 178*s**10 - 211*s**9 + 223*s**8 - 211*s**7 + 178*s**6 - 133*s**5 + 87*s**4 - 48*s**3 + 22*s**2 - 7*s + 1'}[end]
s=sp.symbols('s'); co=[int(c) for c in sp.Poly(sp.sympify(pol),s).all_coeffs()]; n=len(co)-1
F=Field(co)
mp.mp.dps=50
R=mp.polyroots(co,maxsteps=300,extraprec=300)
rn=np.array([complex(r) for r in R]); Pw=np.array([rn**k for k in range(D+1)])
reals=[i for i,r in enumerate(R) if abs(mp.im(r))<1e-30]; cpl=[i for i,r in enumerate(R) if mp.im(r)>1e-30]
pl=reals+cpl; w=np.array([1.0]*len(reals)+[2.0]*len(cpl))
U=[]; XS=[]
it=itertools.product(range(-C,C+1),repeat=D+1)
while True:
    chunk=list(itertools.islice(it,400000))
    if not chunk: break
    A_=np.array(chunk,dtype=np.int64); X_=A_@Pw; N_=np.prod(X_,axis=1).real
    ok_=np.where(np.abs(np.abs(N_)-1)<1e-6)[0]
    for i in ok_: U.append(tuple(int(t) for t in A_[i])); XS.append(X_[i])
X=np.array(XS); ok=np.arange(len(U))
print('units found (norm +-1, coeffs in [-%d,%d], deg<=%d):'%(C,C,D), len(U))
Lg=np.log(np.abs(X[:,pl]))*w                       # weighted log embedding
r=len(pl)-1
# greedy independent set by smallest log-length
order=np.argsort(np.linalg.norm(Lg,axis=1))
basis=[]
for i in order:
    if np.linalg.matrix_rank(Lg[basis+[i]],tol=1e-8)==len(basis)+1: basis.append(i)
    if len(basis)==r: break
print('unit rank expected', r, ' independent found', len(basis))
Bm=Lg[basis]
# express every found unit in the basis; denominators reveal a finer lattice
den=1; coords=[]
for i in range(len(U)):
    c=np.linalg.lstsq(Bm.T,Lg[i],rcond=None)[0]
    fr=[Fr(float(t)).limit_denominator(60) for t in c]
    for f in fr: den=den*f.denominator//math.gcd(den,f.denominator)
    coords.append(fr)
print('common denominator of coordinates of all found units over the chosen basis:', den)
reg=abs(np.linalg.det(Bm[:, :r])) if len(basis)==r else -1
print('regulator of chosen basis:', reg)
pickle.dump((co,[U[i] for i in basis],U,[[str(f) for f in c] for c in coords],den,reg),open(f'{end}_units.pkl','wb'))
