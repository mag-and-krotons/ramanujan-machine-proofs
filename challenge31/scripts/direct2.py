import pickle, sympy as sp, mpmath as mp
mp.mp.dps=45
M,u,x,y=sp.symbols('M u x y')
phi=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[0]); PP=sp.Poly(phi,u)
Lx=sp.sympify(pickle.load(open('riley_11_9.pkl','rb'))[1]); fL=sp.lambdify((M,u),Lx,'mpmath')
cs=[sp.lambdify(M,c,'mpmath') for c in PP.all_coeffs()]
A=sp.sympify('L**5 + L**4*(M**14 - M**12 + 3*M**4 + 4*M**2 - 2) + L**3*(-2*M**18 + 5*M**16 + M**14 - 4*M**12 + 6*M**8 + 5*M**6 + 2*M**4 - 4*M**2 + 1) + L**2*(M**22 - 4*M**20 + 2*M**18 + 5*M**16 + 6*M**14 - 4*M**10 + M**8 + 5*M**6 - 2*M**4) + L*(-2*M**22 + 4*M**20 + 3*M**18 - M**10 + M**8) + M**22').subs({'M':x,'L':y})
fx=sp.lambdify((x,y),sp.diff(A,x),'mpmath'); fy=sp.lambdify((x,y),sp.diff(A,y),'mpmath')
al=mp.mpf('0.3492685047999961252083350312788495684847'); be=mp.mpf('0.4068130813367897623840114288734166034218')
def uat(t): return mp.findroot(lambda s: mp.polyval([c(t) for c in cs],s), mp.mpf(-2.92933)+(t-al)/(be-al)*mp.mpf(0.03785))
def f(t):
    yv=1/fL(t,uat(t)); dy=-fx(t,yv)/fy(t,yv)
    return mp.log(t)*dy/yv - mp.log(yv)/t
print('direct', mp.quad(f,mp.linspace(al,be,9)))
print('4pi^2/85', 4*mp.pi**2/85)
