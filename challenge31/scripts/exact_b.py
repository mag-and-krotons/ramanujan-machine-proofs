import pickle, itertools, random, sympy as sp, mpmath as mp
from fractions import Fraction
M,u=sp.symbols('M u')
phi=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0])
keys,facs,G,sol,vs=pickle.load(open('exact_a.pkl','rb'))
facs=[sp.sympify(f) for f in facs]; n=len(facs)
for i,f in enumerate(facs): print(i, 'deg_u',sp.degree(f,u),'deg_M',sp.degree(f,M), str(f)[:90])
mp.mp.dps=60; random.seed(5); pts=[]
cs=[sp.lambdify(M,c,'mpmath') for c in sp.Poly(phi,u).all_coeffs()]
while len(pts)<40:
    Mv=mp.mpc(random.uniform(0.3,1.6),random.uniform(-0.8,0.8))
    for r in mp.polyroots([c(Mv) for c in cs],maxsteps=300,extraprec=300): pts.append((Mv,r))
fl=[sp.lambdify((M,u),f,'mpmath') for f in facs]
A=mp.matrix([[mp.log(abs(f(a,b))) for f in fl]+[1] for a,b in pts])
U,S,Vt=mp.svd_r(A)
null=[[Vt[i,j] for j in range(n+1)] for i in range(len(S)) if S[i]<mp.mpf(10)**-35]
# RREF over rows
rows=null; piv=[]
for r in range(len(rows)):
    c=max(range(n+1), key=lambda j: abs(rows[r][j]) if j not in piv else -1)
    pv=rows[r][c]; rows[r]=[x/pv for x in rows[r]]
    for o in range(len(rows)):
        if o!=r: f=rows[o][c]; rows[o]=[a-f*b for a,b in zip(rows[o],rows[r])]
    piv.append(c)
rels=[]
for row in rows:
    fr=[Fraction(mp.nstr(x,45)).limit_denominator(1000) for x in row]
    den=1
    for f in fr: den=den*f.denominator//__import__('math').gcd(den,f.denominator)
    ints=[int(f*den) for f in fr]; rels.append(ints); print('relation (exponents on factors, last=const):', ints)
# exact verification: prod f^r  =  c * (unit)  on the curve
for ints in rels:
    pos=sp.Integer(1); neg=sp.Integer(1)
    for f,e in zip(facs,ints[:n]):
        if e>0: pos*=f**e
        elif e<0: neg*=f**(-e)
    # value of constant numerically
    a,b=pts[0]
    cval=sp.lambdify((M,u),pos/neg,'mpmath')(a,b)
    c=sp.nsimplify(complex(cval).real, rational=True) if abs(complex(cval).imag)<1e-30 else None
    print('constant ~', mp.nstr(cval,30), '->', c)
    r=sp.rem(sp.Poly(sp.expand(pos-c*neg),u),sp.Poly(phi,u))
    print('   pos - c*neg mod phi is zero:', r.is_zero)
pickle.dump(rels,open('exact_rels.pkl','wb'))
