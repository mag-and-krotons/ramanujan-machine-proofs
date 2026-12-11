import sys, pickle, itertools, math, numpy as np, mpmath as mp, sympy as sp
from fractions import Fraction as Fr
from field import Field
end=sys.argv[1]; p=int(sys.argv[2]); K=int(sys.argv[3]); A=int(sys.argv[4]); fidx=[int(t) for t in sys.argv[5].split(',')]
co,basis,U,coords,den,reg=pickle.load(open(f'{end}_units.pkl','rb'))
F=Field(co); n=F.n; one=F.one(); neg=lambda a: tuple(-c for c in a)
s=sp.symbols('s')
uval,vals=pickle.load(open('../endvals.pkl','rb'))[end]
gens=[F.red([Fr(c) for c in b]) for b in basis]+[F.from_sympy(vals[i],s) for i in fidx]
ng=len(gens)
mp.mp.dps=40
R=mp.polyroots(co,maxsteps=300,extraprec=300)
logG=np.array([[complex(mp.log(sum(mp.mpf(c.numerator)/c.denominator*r**k for k,c in enumerate(g)))) for r in R] for g in gens])
lp=math.log(p)
rngs=[range(-K,K+1)]*(ng-len(fidx))+[range(-A,A+1)]*len(fidx)
E=np.array(list(itertools.product(*rngs)),dtype=np.int64)
cand=[]
for sg in (1,-1):
    for ch in range(0,len(E),250000):
        Ec=E[ch:ch+250000]; X=sg*np.exp(Ec@logG); Y=1-X
        with np.errstate(divide='ignore',invalid='ignore'):
            lN=np.log(np.abs(Y)).sum(axis=1)/lp
        ok=np.where(np.abs(lN-np.round(lN))<1e-7)[0]
        for i in ok: cand.append((sg,tuple(int(t) for t in Ec[i])))
print('norm-filter survivors:',len(cand))
pw={}
def gp(i,e):
    if (i,e) not in pw: pw[(i,e)]=F.pow(gens[i],e)
    return pw[(i,e)]
def elem(sg,e):
    x=one
    for i,t in enumerate(e):
        if t: x=F.mul(x,gp(i,t))
    return x if sg==1 else neg(x)
# exact: keep x if 1-x has S-smooth norm (exact integer check via high-precision product and denominators)
def snorm_ok(a):
    D=1
    for c in a: D=D*c.denominator//math.gcd(D,c.denominator)
    ai=[int(c*D) for c in a]; Nn=mp.mpf(1)
    for r in R: Nn*=sum(c*r**k for k,c in enumerate(ai))
    Ni=int(mp.nint(mp.re(Nn)))
    if abs(mp.re(Nn)-Ni)>1e-8 or Ni==0: return False
    for q in (p,):
        while Ni%q==0: Ni//=q
        while D%q==0: D//=q
    return abs(Ni)==1 and D==1
exc=[]
for sg,e in cand:
    x=elem(sg,e)
    if snorm_ok(F.sub(one,x)): exc.append(x)
print('exceptional (exact):',len(exc))
pickle.dump((co,exc),open(f'{end}_excfull.pkl','wb'))
