"""Symbolic checks for the proofs in proofs.tex (SymPy). Every check prints True.

Conventions: CF = a(0) + b(1)/(a(1) + b(2)/(a(2) + ...)); p_n = a(n) p_{n-1} + b(n) p_{n-2}, p_{-1} = 1, p_0 = a(0).
If p_n = prod_{j=0}^n r(j), then r(0) = a(0) and r(n+1) r(n) = a(n+1) r(n) + b(n+1).
"""
import sympy as sp
n, k, m = sp.symbols('n k m')

def check(name, cond):
    print(f"{name}: {bool(cond)}")

# 1. 1/(1 - log 2)
a = 3*n**2 + 7*n + 4; b = -2*n**2*(n+1)**2; r = 2*(n+1)*(n+2)
check("log2: r(0) = a(0)", r.subs(n, 0) == a.subs(n, 0))
check("log2: r(n+1) r(n) = a(n+1) r(n) + b(n+1)", sp.expand(r.subs(n, n+1)*r - a.subs(n, n+1)*r - b.subs(n, n+1)) == 0)
Tk = 1/(2**(k+1)*(k+1)*(k+2))
check("log2: T_k/T_{k-1} = -b(k)/(r(k) r(k-1))", sp.simplify(Tk/Tk.subs(k, k-1) + b.subs(n, k)/(r.subs(n, k)*r.subs(n, k-1))) == 0)
check("log2: T_0 = 1/a(0)", Tk.subs(k, 0) == 1/a.subs(n, 0))

# 2. mixed zeta: (n+2)^d c(n+2) = a(n+1) c(n+1) - (n+1)^d c(n), c(0) = 1;
#    1/(m^d c(m-1) c(m)) = sum_j alpha_j / m^j + H(m) - H(m+1)
mixed = [
 (4, n**4+(n+1)**4+2*(n**2+(n+1)**2), 2*n+1, {2: -4, 4: -1}, 8/(2*m-1)),
 (5, n**5+(n+1)**5+6*(n**3+(n+1)**3), 3*n**2+3*n+1, {3: 3, 5: 1}, -sp.Rational(9, 2)/(3*m**2-3*m+1)),
 (5, n**5+(n+1)**5+6*(n**3+(n+1)**3)-4*(2*n+1), n**2+n+1, {3: -1, 5: 1}, sp.Rational(1, 2)/(m**2-m+1)),
 (5, n**5+(n+1)**5+16*(n**3+(n+1)**3)-4*(2*n+1), (5*n**4+10*n**3+19*n**2+14*n+4)/4, {3: sp.Rational(11, 4), 5: 1},
     -(110*m**2-110*m+273)/(16*(5*m**4-10*m**3+19*m**2-14*m+4))),
 (7, n**7+(n+1)**7+8*(n**5+(n+1)**5)-8*(n**3+(n+1)**3)+4*(2*n+1), 2*n**2+2*n+1, {3: -4, 7: 1}, 4/(2*m**2-2*m+1)),
]
for i, (d, a, c, al, H) in enumerate(mixed, 1):
    check(f"mixed {i}: c(0) = 1", c.subs(n, 0) == 1)
    check(f"mixed {i}: recurrence for c", sp.expand((n+2)**d*c.subs(n, n+2) - a.subs(n, n+1)*c.subs(n, n+1) + (n+1)**d*c) == 0)
    split = 1/(m**d*c.subs(n, m-1)*c.subs(n, m)) - sum(v/m**j for j, v in al.items()) - (H - H.subs(m, m+1))
    check(f"mixed {i}: partial-fraction split", sp.simplify(split) == 0)
    print(f"mixed {i}: 1/CF = {sum(v*sp.Symbol(f'zeta({j})') for j, v in al.items()) + H.subs(m, 1)}")

# 3. pi^2 rows: T_k = f(k) u_k, u_k = x^{k+1} k!^2/(2k+2)!, f(k) = A + R(k+1) u_{k+1}/u_k - R(k)
rows = {
 3: (3*n*(n+1)+1, -2*n**4+3*n**3, (n+1)*(2*n-1)*(n**2+5*n+2)/(n**2+3*n-2), sp.Rational(1, 2), (k+1)*(2*k+1)/(2*(k**2+3*k-2)), 2, 16/(sp.pi**2+4)),
 6: (n*(3*n+7)+3, -n**2*(n+2)*(2*n-1), (n+3)*(2*n+1), sp.Rational(1, 2), (2*k+1)/(2*(k+2)), 2, 16/(sp.pi**2-4)),
 7: (n*(3*n+7)+3, -n**2*(n+2)*(2*n-3), (n+3)*(2*n-1)*(n**2+9*n+4)/(n**2+7*n-4), sp.Rational(1, 4), k*(k+7)*(2*k+1)/(4*(k+2)*(k**2+7*k-4)), 2, 32/sp.pi**2),
 8: (n*(3*n+11)+9, -n*(n+2)**2*(2*n-1), (n+3)*(2*n+1)*(n**2+9*n+12)/(n**2+7*n+4), sp.Rational(1, 2), (2*k+1)*(k**2+7*k+8)/(2*(k+2)*(k**2+7*k+4)), 2, 16/(sp.pi**2-8)),
 9: (n*(3*n+11)+9, -n*(n+2)**2*(2*n+1), (n+3)*(2*n+3), sp.Rational(-1, 2), -(2*k+3)/(2*(k+2)), 2, 16/(12-sp.pi**2)),
 10: (n*(3*n+15)+15, -n*(n+2)*(n+4)*(2*n+1), (n+5)*(2*n+3), sp.Rational(-3, 4), -3*(2*k**3+15*k**2+39*k+32)/(4*(k+2)*(k+3)*(k+4)), 2, 32/(32-3*sp.pi**2)),
 12: (n*(5*n+14)+10, -2*n**3*(2*n+3), 2*(n+1)*(2*n+5), 1, 8*(k+1)/(3*(2*k+3)), 1, 18/(sp.pi**2-8)),
}
for row, (a, b, r, A, R, x, target) in rows.items():
    check(f"pi2 row {row}: r(0) = a(0)", sp.simplify(r.subs(n, 0) - a.subs(n, 0)) == 0)
    check(f"pi2 row {row}: r(n+1) r(n) = a(n+1) r(n) + b(n+1)", sp.simplify(r.subs(n, n+1)*r - a.subs(n, n+1)*r - b.subs(n, n+1)) == 0)
    ur = sp.Integer(x)*(k+1)**2/((2*k+3)*(2*k+4))
    f = A + R.subs(k, k+1)*ur - R
    Tr = -b.subs(n, k)/(r.subs(n, k)*r.subs(n, k-1))
    check(f"pi2 row {row}: f(k)/f(k-1) = (T_k/T_{{k-1}})/(u_k/u_{{k-1}})", sp.simplify(f/f.subs(k, k-1) - Tr/ur.subs(k, k-1)) == 0)
    u0 = sp.Rational(x, 2)
    check(f"pi2 row {row}: f(0) u_0 = 1/a(0)", sp.simplify(f.subs(k, 0)*u0 - 1/a.subs(n, 0)) == 0)
    S = sp.pi**2/8 if x == 2 else sp.pi**2/18
    check(f"pi2 row {row}: 1/(A S(x) - R(0) u_0) = value", sp.simplify(1/(A*S - R.subs(k, 0)*u0) - target) == 0)

# 4. Catalan base: tau(n,k) = r_k n!(2k)!/(n+2k+1)!, r_k = (C(2k,k)/4^k)^2, H = -2k(2k+n+1) tau
kk = sp.symbols('kk', integer=True, nonnegative=True); nn = sp.symbols('nn', integer=True, positive=True)
rk = (sp.binomial(2*kk, kk)/4**kk)**2
tau = lambda N, K: rk.subs(kk, K)*sp.factorial(N)*sp.factorial(2*K)/sp.factorial(N+2*K+1)
Hc = lambda N, K: -2*K*(2*K+N+1)*tau(N, K)
lhs = 2*nn**2*tau(nn-1, kk) - (3*nn**2+3*nn+1)*tau(nn, kk) + (nn+1)**2*tau(nn+1, kk)
check("catalan base: 2n^2 tau(n-1,k) - a(n) tau(n,k) + (n+1)^2 tau(n+1,k) = H(n,k+1) - H(n,k)",
      sp.simplify(sp.combsimp((lhs - (Hc(nn, kk+1) - Hc(nn, kk)))/tau(nn, kk))) == 0)
