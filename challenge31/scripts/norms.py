import pickle, sympy as sp
M,u,L,s=sp.symbols('M u L s')
uML=sp.sympify(pickle.load(open('u_of_ML.pkl','rb')))
keys,facs,G,sol,vs=pickle.load(open('exact_a.pkl','rb'))
facs=[sp.sympify(f) for f in facs]
ends={'alpha':(sp.sympify('s**12 - 3*s**11 + 4*s**10 - 5*s**9 + 6*s**8 - 7*s**7 + 7*s**6 - 7*s**5 + 6*s**4 - 5*s**3 + 4*s**2 - 3*s + 1'), s**2, 1/s),
      'beta':(sp.sympify('s**16 - 7*s**15 + 22*s**14 - 48*s**13 + 87*s**12 - 133*s**11 + 178*s**10 - 211*s**9 + 223*s**8 - 211*s**7 + 178*s**6 - 133*s**5 + 87*s**4 - 48*s**3 + 22*s**2 - 7*s + 1'), s, 1/s)}
out={}
for nm,(p,Ms,Ls) in ends.items():
    P=sp.Poly(p,s)
    us=sp.cancel(uML.subs({M:Ms,L:Ls}))
    un,ud=sp.fraction(us)
    inv=sp.invert(sp.Poly(ud,s),P)
    uval=sp.rem(sp.Poly(sp.expand(un),s)*inv,P)
    print(nm,'u =',uval.as_expr())
    vals=[]
    for f in facs:
        e=sp.together(f.subs({M:Ms,u:uval.as_expr()}))
        n,d=sp.fraction(e)
        nv=sp.rem(sp.Poly(sp.expand(n),s),P); 
        N=sp.resultant(P,nv)/sp.resultant(P,sp.Poly(d,s)) if sp.Poly(d,s).degree()>0 else sp.resultant(P,nv)/sp.Poly(d,s).LC()**P.degree()
        vals.append(str(nv.as_expr()))
        print('   norm of',str(f)[:40],'=',sp.factorint(N) if N!=0 else 0)
    out[nm]=(str(uval.as_expr()),vals)
pickle.dump(out,open('endvals.pkl','wb'))
