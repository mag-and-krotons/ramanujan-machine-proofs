import pickle, sympy as sp
M,u,L,m = sp.symbols('M u L m')
phi,Lx = pickle.load(open('riley_11_9.pkl','rb'))
phi = sp.sympify(phi); Lx = sp.sympify(Lx)
# reduce L modulo phi to lower degree in u
n,d = sp.fraction(sp.together(Lx))
n = sp.rem(sp.Poly(n,u), sp.Poly(phi,u)).as_expr()
d = sp.rem(sp.Poly(d,u), sp.Poly(phi,u)).as_expr()
print('L numerator deg u', sp.degree(n,u), 'denominator', sp.factor(d))
res = sp.resultant(phi, sp.expand(L*d - n), u)
f = sp.factor_list(res)
for fac,e in f[1]: print(e, sp.degree(fac,L), sp.degree(fac,M), str(fac)[:120])
given = sp.sympify('L**5 + L**4*(M**14 - M**12 + 3*M**4 + 4*M**2 - 2) + L**3*(-2*M**18 + 5*M**16 + M**14 - 4*M**12 + 6*M**8 + 5*M**6 + 2*M**4 - 4*M**2 + 1) + L**2*(M**22 - 4*M**20 + 2*M**18 + 5*M**16 + 6*M**14 - 4*M**10 + M**8 + 5*M**6 - 2*M**4) + L*(-2*M**22 + 4*M**20 + 3*M**18 - M**10 + M**8) + M**22')
print('given irreducible?', len(sp.factor_list(given)[1]))
for fac,e in f[1]:
    for sub in [{}, {L:1/L}, {M:1/M}, {L:1/L,M:1/M}]:
        g2 = sp.numer(sp.together(given.subs(sub, simultaneous=True)))
        if sp.degree(fac,L)>=1 and sp.rem(sp.Poly(fac,L,M), sp.Poly(g2,L,M)).is_zero if False else False: pass
        q = sp.cancel(sp.expand(fac)/sp.expand(g2))
        if q.is_number: print('MATCH with substitution', sub, 'ratio', q)
pickle.dump((str(phi),str(n),str(d)),open('curve.pkl','wb'))
