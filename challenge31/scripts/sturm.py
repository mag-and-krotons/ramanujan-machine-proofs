import pickle, sympy as sp
M,u=sp.symbols('M u')
phi=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0])
keys,facs,G,sol,vs=pickle.load(open('exact_a.pkl','rb'))
facs=[sp.sympify(f) for f in facs]
lo,hi=sp.Rational(349,1000),sp.Rational(407,1000)   # contains [alpha,beta] = [0.34926.., 0.40681..]
def count(poly):
    P=sp.Poly(poly,M); return P.count_roots(lo,hi)
d=sp.discriminant(phi,u); print('discriminant of phi in u: real roots in [0.349,0.407]:', count(d), '; leading coeff in u:', sp.Poly(phi,u).LC())
for i,f in enumerate(facs):
    if sp.degree(f,u)==0: print(i,f,'(no u) roots:',count(f)); continue
    r=sp.resultant(f,phi,u); print(i, 'Res_u(f,phi): roots in interval =', count(r))
