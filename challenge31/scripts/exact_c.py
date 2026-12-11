import pickle, itertools
from fractions import Fraction
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
keys,facs,G,sol,vs=pickle.load(open('exact_a.pkl','rb'))
rels=pickle.load(open('exact_rels.pkl','rb')); n=len(keys)
def vec(gname, s=1):
    v=[Fraction(0)]*n
    for k,e in G[gname].items(): v[keys.index(k)]+=s*e
    return v
def bv(a,b,s=1):
    a,b=sorted([a,b],key=vs.index); return vec((a,b),s)
def add(*vs_): return [sum(x) for x in zip(*vs_)]
P=list(itertools.combinations(range(n),2))
def wedge(v,w): return [v[i]*w[j]-v[j]*w[i] for i,j in P]
lhs=wedge(vec('x'), vec('L',-1))
rhs=[Fraction(0)]*len(P)
for (i,j,k,l),c in sol.items():
    z=add(bv(i,j),bv(k,l),bv(i,k,-1),bv(j,l,-1)); w=add(bv(i,l),bv(j,k),bv(i,k,-1),bv(j,l,-1))
    rhs=[a+c*b for a,b in zip(rhs,wedge(z,w))]
diff=[a-b for a,b in zip(lhs,rhs)]
print('difference before relations is zero:', all(x==0 for x in diff))
# is diff in span{ r ^ e_k } ?
cols=[]
for r in rels:
    rv=[Fraction(x) for x in r[:n]]
    for k in range(n):
        e=[Fraction(0)]*n; e[k]=Fraction(1); cols.append(wedge(rv,e))
A=DomainMatrix([[QQ(c[t].numerator,c[t].denominator) for c in cols] for t in range(len(P))],(len(P),len(cols)),QQ)
b=DomainMatrix([[QQ(x.numerator,x.denominator)] for x in diff],(len(P),1),QQ)
print('rank', A.rank(), 'augmented', A.hstack(b).rank(), '=> identity holds exactly' if A.rank()==A.hstack(b).rank() else '=> FAILS')
