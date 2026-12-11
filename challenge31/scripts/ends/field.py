# exact arithmetic in Q(s) = Q[s]/(p), elements as tuples of Fractions (length n)
from fractions import Fraction as Fr
class Field:
    def __init__(self, coeffs):          # monic p, coeffs high->low ints
        self.p=[Fr(c) for c in coeffs]; self.n=len(coeffs)-1
    def red(self, a):
        a=list(a); n=self.n
        for i in range(len(a)-1, n-1, -1):   # a low->high
            c=a[i]
            if c:
                for j in range(n+1):          # p low->high = reversed
                    a[i-n+j]-=c*self.p[n-j]
        return tuple(a[:n]+[Fr(0)]*(n-len(a[:n])))
    def mul(self,a,b):
        r=[Fr(0)]*(2*self.n)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: r[i+j]+=x*y
        return self.red(r)
    def one(self): return tuple([Fr(1)]+[Fr(0)]*(self.n-1))
    def sub(self,a,b): return tuple(x-y for x,y in zip(a,b))
    def inv(self,a):
        # solve a*x = 1 via multiplication matrix
        n=self.n; cols=[]
        e=self.one()
        basis=[tuple(Fr(1) if k==i else Fr(0) for k in range(n)) for i in range(n)]
        Mt=[self.mul(a,b) for b in basis]       # column i = a*s^i
        A=[[Mt[j][i] for j in range(n)]+[Fr(1) if i==0 else Fr(0)] for i in range(n)]
        for c in range(n):
            piv=next(r for r in range(c,n) if A[r][c]!=0); A[c],A[piv]=A[piv],A[c]
            pv=A[c][c]; A[c]=[x/pv for x in A[c]]
            for r in range(n):
                if r!=c and A[r][c]!=0:
                    f=A[r][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
        return tuple(A[i][n] for i in range(n))
    def pow(self,a,e):
        if e<0: a=self.inv(a); e=-e
        r=self.one()
        while e:
            if e&1: r=self.mul(r,a)
            a=self.mul(a,a); e>>=1
        return r
    def from_sympy(self, expr, s):
        import sympy as sp
        P=sp.Poly(sp.sympify(expr), s)
        c=[Fr(0)]*(max(P.degree()+1,self.n))
        for (k,),v in P.terms(): c[k]=Fr(int(sp.numer(v)),int(sp.denom(v)))
        return self.red(c)
