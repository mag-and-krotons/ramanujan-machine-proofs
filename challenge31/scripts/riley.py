# Riley representation of the 2-bridge knot b(p,q); A-polynomial by elimination.
import sys, sympy as sp
M,u,L = sp.symbols('M u L')
p,q = int(sys.argv[1]), int(sys.argv[2])
eps = [(-1)**((i*q)//p) for i in range(1,p)]
A = sp.Matrix([[M,1],[0,1/M]]); B = sp.Matrix([[M,0],[-u,1/M]])
Ai, Bi = A.inv(), B.inv()
W = sp.eye(2)
for i,e in enumerate(eps):
    g = (B if e==1 else Bi) if i%2==0 else (A if e==1 else Ai)
    W = W*g
W = W.applyfunc(sp.expand)
R = (A*W - W*B).applyfunc(lambda t: sp.factor(sp.together(t)))
nums = [sp.numer(sp.together(t)) for t in R if t!=0]
g = nums[0]
for t in nums[1:]: g = sp.gcd(g,t)
phi = sp.factor(g); print('riley gcd:', phi)
# longitude: reversed word * word * a^(-2 sigma)
Wr = sp.eye(2)
for i,e in reversed(list(enumerate(eps))):
    g = (B if e==1 else Bi) if i%2==0 else (A if e==1 else Ai)
    Wr = Wr*g
sig = sum(eps)
lam = (Wr*W*(A**(-2*sig))).applyfunc(lambda t: sp.factor(sp.together(t)))
print('lambda21 (should vanish on curve):', sp.factor(lam[1,0]))
Lexpr = sp.together(lam[0,0])
import pickle; pickle.dump((str(phi),str(Lexpr)),open(f'riley_{p}_{q}.pkl','wb'))
print('L =', sp.factor(Lexpr))
