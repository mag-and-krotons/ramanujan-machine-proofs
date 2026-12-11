import pickle, sympy as sp
M,u,L=sp.symbols('M u L')
phi,n,d=[sp.sympify(x) for x in pickle.load(open('curve.pkl','rb'))]   # L_r = n/d, d = M**6
F=sp.QQ.frac_field(M,L)
a=sp.Poly(phi,u,domain=F); b=sp.Poly(sp.expand(L*d-n),u,domain=F)
while b.degree()>1:
    a,b=b,a.rem(b)
    print('deg', b.degree())
u_expr = sp.cancel(-b.coeff_monomial(1)/b.coeff_monomial(u)) if b.degree()==1 else None
print('u = rational function of (M, L_r); size', len(str(u_expr)))
pickle.dump(str(u_expr),open('u_of_ML.pkl','wb'))
