import pickle, itertools
from fractions import Fraction
from sympy import Matrix, QQ
from sympy.polys.matrices import DomainMatrix
vs,gn,_,_ = pickle.load(open('logs.pkl','rb'))
R = pickle.load(open('rels.pkl','rb'))
ng=len(gn)
# each relation row is RREF: pivot coeff 1; pivot = -sum(others)
piv={}
for row in R:
    c=next(i for i,x in enumerate(row) if x!=0)
    piv[c]=row
free=[i for i in range(ng) if i not in piv]
fidx={g:k for k,g in enumerate(free)}
d=len(free)
def coords(i):
    v=[Fraction(0)]*d
    if i in fidx: v[fidx[i]]=Fraction(1); return v
    row=piv[i]
    for j,x in enumerate(row):
        if j!=i and x!=0:
            assert j in fidx, 'pivot depends on pivot'
            v[fidx[j]]-=x
    return v
C=[coords(i) for i in range(ng)]
gi={nm:i for i,nm in enumerate(gn)}
def bi(a,b):
    a_,b_=sorted([a,b],key=vs.index); s=1
    return gi[f'[{a_},{b_}]']
def add(v,w,s=1): return [x+s*y for x,y in zip(v,w)]
def vec_of(mono):  # mono: list of (gen index, exponent)
    v=[Fraction(0)]*d
    for i,e in mono: v=add(v,C[i],e)
    return v
pairs=list(itertools.combinations(range(d),2))
def wedge(v,w): return [v[i]*w[j]-v[j]*w[i] for i,j in pairs]
cols=[]; tup=[]
for T in itertools.combinations(vs,4):
    i,j,k,l=T
    z=vec_of([(bi(i,j),1),(bi(k,l),1),(bi(i,k),-1),(bi(j,l),-1)])
    w=vec_of([(bi(i,l),1),(bi(j,k),1),(bi(i,k),-1),(bi(j,l),-1)])
    cols.append(wedge(z,w)); tup.append(T)
target=wedge(C[gi['M']], [-x for x in C[gi['L']]])   # x ^ y,  y = 1/L
A=DomainMatrix([[QQ(cols[t][r].numerator,cols[t][r].denominator) for t in range(len(cols))] for r in range(len(pairs))],(len(pairs),len(cols)),QQ)
b=DomainMatrix([[QQ(x.numerator,x.denominator)] for x in target],(len(pairs),1),QQ)
print('rank A', A.rank(), 'rank [A|b]', A.hstack(b).rank())
pickle.dump((tup,cols,target,pairs,free),open('wedge.pkl','wb'))
