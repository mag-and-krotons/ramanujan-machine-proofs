"""pi^2 row 11 from row 3 (proved by telescoping) through the gauge U(n): K3(n) U(n+1) = U(n) K11(n)."""
import sympy as sp
n = sp.symbols('n'); P = sp.Symbol('pi2')
a3, b3 = 3*n*(n+1)+1, -2*n**4+3*n**3
a11, b11 = n*(3*n+9)+7, -(n+1)**3*(2*n-3)
K = lambda a, b: sp.Matrix([[0, b], [1, a]])
U = sp.Matrix([[-n**3/2, n**3*(-2*n**2-7*n+15)/2], [n/2+2, n**3+sp.Rational(15, 2)*n**2+sp.Rational(13, 2)*n+2]])
print("identity K3(n) U(n+1) = U(n) K11(n):", sp.simplify(K(a3, b3)*U.subs(n, n+1) - U*K(a11, b11)) == sp.zeros(2, 2))
print("det U(n) =", sp.factor(U.det()), "(no root at integers n >= 1)")
A3 = sp.Matrix([[1, a3.subs(n, 0)], [0, 1]]); A11 = sp.Matrix([[1, a11.subs(n, 0)], [0, 1]])
W = A11*U.subs(n, 1).inv()*A3.inv()
x = 16/(P+4)
print("W(16/(pi^2+4)) = (16+3 pi^2)/(16-pi^2):", sp.simplify((W[0,0]*x+W[0,1])/(W[1,0]*x+W[1,1]) - (16+3*P)/(16-P)) == 0)
