# Certificate: (N+2)^3 R_{N+2} - 4(2N+3)(3(N+1)^2+3(N+1)+1) R_{N+1} + 16(N+1)^3 R_N = G(t+1) - G(t),  G = R_N(t) * P(t)/D(t)
import sympy as sp
t,N=sp.symbols('t N')
r1=(t+N/2)**2/(t+N+1)**2                       # R_{N+1}/R_N
r2=r1*(t+(N+1)/2)**2/(t+N+2)**2                # R_{N+2}/R_N
sh=((t+N/2)*(t+(N+1)/2)/((t+sp.Rational(1,2))*(t+N+1)))**2   # R_N(t+1)/R_N(t)
Lop=(N+2)**3*r2-(2*N+3)*(3*(N+1)**2+3*(N+1)+1)*r1+(N+1)**3
for d in range(1,9):
    cs=sp.symbols('c0:%d'%(d+1)); P=sum(c*t**i for i,c in enumerate(cs))
    D=(t+N+1)**2
    W=(t-sp.Rational(1,2))**2*P/D
    G=W; G1=W.subs(t,t+1)*sh
    expr=sp.together(G1-G-Lop); num=sp.numer(expr)
    eqs=sp.Poly(sp.expand(num),t).coeffs()
    sol=sp.solve(eqs,cs,dict=True)
    if sol:
        Ps=sp.factor(P.subs(sol[0])); print('degree',d,' P =',Ps); break
    print('degree',d,'none')
import pickle; pickle.dump(str(Ps),open('cert1.pkl','wb'))
