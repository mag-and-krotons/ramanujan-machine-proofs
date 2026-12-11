# Exact Bloch-group reduction at an endpoint, using only:
#   (2-term)  L(t)+L(1-t)=pi^2/6, t in (0,1)
#   (Abel)    L(x)+L(y)=L(xy)+L(x(1-y)/(1-xy))+L(y(1-x)/(1-xy)), x,y in (0,1)
#   (moves)   l(z)=-L(z/(z-1)) for z<0 ;  l(z)=pi^2/3-L(1/z) for z>1     (l = Re Li2 + 1/2 log|z|log|1-z|)
import pickle, sys, itertools, mpmath as mp, numpy as np, sympy as sp
from fractions import Fraction as Fr
from field import Field
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
mp.mp.dps=40
end=sys.argv[1]
co,W=pickle.load(open(f'{end}_W.pkl','rb'))
F=Field(co); n=F.n; one=F.one()
allr=mp.polyroots(co,maxsteps=300,extraprec=300)
sreal={'alpha':'0.590989428670','beta':'0.406813081337'}[end]
r0=mp.re(min(allr,key=lambda r: abs(r-mp.mpf(sreal))))
rn=np.array([complex(r) for r in allr]); Pw=np.array([rn**k for k in range(n)])
def fl(a): return np.array([float(c) for c in a])@Pw
def real(a): return sum(mp.mpf(c.numerator)/c.denominator*r0**k for k,c in enumerate(a))
elems={}            # key -> (float embedding vector)
def add(a):
    if a in elems: return
    elems[a]=fl(a)
inv_cache={}
def inv(a):
    if a not in inv_cache: inv_cache[a]=F.inv(a)
    return inv_cache[a]
def orbit(a):
    b=F.sub(one,a); ia=inv(a); ib=inv(b)
    return [a,b,ia,ib,F.sub(one,ia),F.sub(one,ib)]
seed=[]
for cf in W: seed.append(F.red([Fr(c) for c in cf]))
# previous H-based exceptional set and the z_T
try:
    co2,sreal2,B,gcoord,bexp,prs,cands=pickle.load(open(f'{end}_cand.pkl','rb'))
    comp=pickle.load(open(f'{end}_comp.pkl','rb'))
    Bf=[tuple(Fr(c) for c in b) for b in B]
    def fromkey(k):
        x=one
        for b,e in zip(Bf,k[1]):
            if e: x=F.mul(x,F.pow(b,e))
        return x if k[0]==1 else tuple(-c for c in x)
    seen=set()
    for k in comp:
        rep=min([k,comp[k]])
        if rep in seen: continue
        seen.add(rep); seed.append(fromkey(k))
except FileNotFoundError: pass
E01,rels,rconst,target,tconst,zk=pickle.load(open(f'{end}_sys.pkl','rb'))
zel=[(fromkey(kz),Fr(c)) for kz,c,_ in zk]
for z,_ in zel: seed.append(z)
for a in seed:
    for b in orbit(a): add(b)
if len(sys.argv)>2:
    co_,ks=pickle.load(open(sys.argv[2],'rb'))
    for k in ks: add(k)
print('elements (orbit-closed):',len(elems))
keys=list(elems)
rv={k:real(k) for k in keys}
E01=[k for k in keys if 0<rv[k]<1]
idx={k:i for i,k in enumerate(E01)}
print('in (0,1):',len(E01))
# hash on embedding vector
def hk(v): return tuple(np.round(np.concatenate([v.real,v.imag])*1e6).astype(np.int64))
H={hk(elems[k]):k for k in E01}
V=np.array([elems[k] for k in E01])
relr=[]; relc=[]; relxy=[]
for i,x in enumerate(E01):
    prods=V[i:]*V[i]
    for jj,pv in enumerate(prods):
        h=hk(pv); k=H.get(h)
        if k is None: continue
        y=E01[i+jj]; xy=F.mul(x,y)
        if xy!=k: continue
        omxy=F.sub(one,xy); iom=inv(omxy)
        u=F.mul(F.mul(x,F.sub(one,y)),iom); v=F.mul(F.mul(y,F.sub(one,x)),iom)
        if u not in idx or v not in idx: 
            continue
        r={}
        for t,c in ((x,1),(y,1),(xy,-1),(u,-1),(v,-1)): r[idx[t]]=r.get(idx[t],0)+c
        r={a:b for a,b in r.items() if b}
        if r: relr.append(r); relc.append(Fr(0)); relxy.append((idx[x],idx[y]))
for x in E01:
    y=F.sub(one,x); r={idx[x]:1}; r[idx[y]]=r.get(idx[y],0)+1; relr.append(r); relc.append(Fr(1)); relxy.append(('two',idx[x]))
print('relations:',len(relr))
# target
tgt={}; tc=Fr(0)
for z,c in zel:
    zr=real(z)
    if 0<zr<1: k,sg,cs=z,1,0
    elif zr<0: k,sg,cs=F.mul(z,inv(F.sub(z,one))),-1,0
    else: k,sg,cs=inv(z),-1,2
    tc+=c*cs; tgt[idx[k]]=tgt.get(idx[k],0)+c*sg
N=len(E01); m=len(relr)
A=DomainMatrix([[QQ(relr[j].get(i,0)) for j in range(m)] for i in range(N)],(N,m),QQ)
b=DomainMatrix([[QQ(tgt.get(i,Fr(0)).numerator,tgt.get(i,Fr(0)).denominator)] for i in range(N)],(N,1),QQ)
ra=A.rank(); rab=A.hstack(b).rank(); print('rank',ra,'with target',rab, ' quotient dim', N-ra)
if ra==rab:
    Mx=A.hstack(b).rref()[0].to_Matrix(); lam=[0]*m
    for row in Mx.tolist():
        nz=[j for j,x in enumerate(row[:m]) if x!=0]
        if nz: lam[nz[0]]=row[m]
    val=tc+sum(Fr(int(sp.numer(l)),int(sp.denom(l)))*c for l,c in zip(lam,relc))
    print('PROVED  S =',val/6,'* pi^2')
    used=[j for j,l in enumerate(lam) if l!=0]
    pickle.dump(dict(co=co,E01=[tuple(map(str,k)) for k in E01],rels=[(relxy[j],str(lam[j])) for j in used],zel=[(tuple(map(str,z)),str(c)) for z,c in zel],value=str(val/6)),open(f'{end}_CERT.pkl','wb'))
    print('certificate: relations used',len(used))
pickle.dump((co,list(elems.keys())),open(f'{end}_elems_out.pkl','wb'))
