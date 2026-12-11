import pickle, mpmath as mp
from fractions import Fraction
mp.mp.dps=50
vs,gn,Lg,pts = pickle.load(open('logs.pkl','rb'))
A = mp.matrix([[mp.mpf(x) for x in row]+[1] for row in Lg])
U,S,Vt = mp.svd_r(A)
ng=len(gn)
null=[i for i in range(len(S)) if S[i]<mp.mpf(10)**-30]
N=[[Vt[i,j] for j in range(ng+1)] for i in null]
# RREF with partial pivoting
m=len(N); cols=ng+1; piv=[]; r=0
for c in range(cols):
    best=max(range(r,m), key=lambda i: abs(N[i][c])) if r<m else None
    if best is None or abs(N[best][c])<mp.mpf(10)**-20: continue
    N[r],N[best]=N[best],N[r]
    pv=N[r][c]; N[r]=[x/pv for x in N[r]]
    for i in range(m):
        if i!=r and abs(N[i][c])>0:
            f=N[i][c]; N[i]=[a-f*b for a,b in zip(N[i],N[r])]
    piv.append(c); r+=1
    if r==m: break
R=[]; bad=0
for row in N:
    fr=[Fraction(str(mp.nstr(x,40))).limit_denominator(10000) for x in row]
    err=max(abs(float(Fraction(str(mp.nstr(x,40)))-f)) for x,f in zip(row,fr))
    if err>1e-25: bad+=1
    R.append(fr[:ng])
print('relations', len(R), 'badly rationalised', bad, 'pivots', [gn[c] if c<ng else 'const' for c in piv][:40])
pickle.dump(R,open('rels.pkl','wb'))
