import pickle, itertools, random, sympy as sp, mpmath as mp
mp.mp.dps = 50
M,u = sp.symbols('M u')
phi = sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0]); PP=sp.Poly(phi,u)
names,keep,vecs = pickle.load(open('vecs.pkl','rb'))
V = {nm:sp.Matrix(sp.sympify(v)) for nm,v in zip(names,vecs)}
def red(expr):
    n,d = sp.fraction(sp.together(expr))
    return sp.rem(sp.Poly(sp.expand(n),u),PP).as_expr(), d
cand = [nm for nm in names]
vs=[]
for nm in cand:
    if all(red(V[nm][0]*V[o][1]-V[nm][1]*V[o][0])[0]!=0 for o in vs): vs.append(nm)
print('distinct:', vs)
pairs = list(itertools.combinations(vs,2))
BR = {}
for a,b in pairs:
    BR[(a,b)] = sp.together(V[a][0]*V[b][1]-V[a][1]*V[b][0])
# x = M, y = 1/L
Lx = sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[1])
gens = [('M', M), ('L', Lx)] + [ (f'[{a},{b}]', BR[(a,b)]) for a,b in pairs]
# points on curve
random.seed(7); pts=[]
while len(pts)<160:
    Mv = mp.mpc(random.uniform(0.3,1.6), random.uniform(-0.8,0.8))
    cs = [complex(c.subs(M, complex(Mv))) for c in PP.all_coeffs()]
    cs = [mp.mpc(c) for c in cs]
    # refine with high precision coefficients
    csh = [sp.N(c.subs(M, sp.Float(str(Mv.real),50)+sp.I*sp.Float(str(Mv.imag),50)),50) for c in PP.all_coeffs()]
    csh = [mp.mpc(complex(sp.re(c)), complex(sp.im(c))) if False else mp.mpc(str(sp.re(c)),str(sp.im(c))) for c in csh]
    for r in mp.polyroots(csh, maxsteps=300, extraprec=300): pts.append((Mv,r))
fl = [sp.lambdify((M,u), g, 'mpmath') for _,g in gens]
Lg = [[mp.log(abs(f(Mv,uv))) for f in fl] for Mv,uv in pts]
pickle.dump((vs,[nm for nm,_ in gens],[[str(x) for x in row] for row in Lg],[(str(a),str(b)) for a,b in pts]),open('logs.pkl','wb'))
print('gens', len(gens), 'points', len(pts))
