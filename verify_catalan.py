"""Catalan family: every row tied to the base row 1 (1/(2G)) by a polynomial gauge U(n):
    K^(i)_n U(n+1) = U(n) K^(j)_n,   K_n = [[0, b(n)], [1, a(n)]],
then CF_j = W(CF_i) with W = A_j U(1)^{-1} A_i^{-1}, A = [[1, a(0)], [0, 1]].
Checks printed for every edge: the matrix identity, det U(n) != 0 for integers n >= 1, and W(value_i) = value_j.
Gauges are found as the null space of the linear system in U's coefficients (degree 4, or 5 for rows 9, 17, 22)."""
import sympy as sp, json
n = sp.symbols('n'); G = sp.Symbol('G')
cat = [
 (3*n*n+3*n+1, -2*n**4), (3*n*n+3*n+1, -2*n**3*(n+1)), (3*n*n+3*n+1, -2*n**3*(n+2)), (3*n*n+3*n+1, -2*n**3*(n+3)),
 (3*n*n+7*n+3, -2*n**3*(n+2)), (3*n*n+7*n+3, -2*n**2*(n+1)*(n+2)), (3*n*n+7*n+3, -2*n**2*(n+2)**2), (3*n*n+7*n+3, -2*n**2*(n+2)*(n+3)),
 (3*n*n+9*n+7, -2*n*(n+1)**3), (3*n*n+11*n+5, -2*n**3*(n+4)), (3*n*n+11*n+5, -2*n**2*(n+1)*(n+4)), (3*n*n+11*n+5, -2*n**2*(n+2)*(n+4)),
 (3*n*n+11*n+9, -2*n**2*(n+2)**2), (3*n*n+11*n+9, -2*n*(n+1)*(n+2)**2), (3*n*n+11*n+9, -2*n*(n+2)**3), (3*n*n+11*n+9, -2*n*(n+2)**2*(n+3)),
 (3*n*n+13*n+13, -2*n*(n+1)**2*(n+3)), (3*n*n+15*n+15, -2*n**2*(n+2)*(n+4)), (3*n*n+15*n+15, -2*n*(n+1)*(n+2)*(n+4)), (3*n*n+15*n+15, -2*n*(n+2)**2*(n+4)),
 (3*n*n+15*n+19, -2*n*(n+2)**3), (3*n*n+17*n+23, -2*n*(n+1)*(n+3)**2),
]
vals = [1/(2*G), 2/(2*G-1), 24/(18*G-11), 720/(450*G-299), 2/(2*G-1), 4/(2*G+1), 16/(6*G-1), 288/(90*G-31), 1/(2-2*G),
        24/(18*G-11), 16/(6*G-1), 64/(18*G+13), 4/(6*G-5), 8/(3-2*G), 32/(2*G+5), 192/(18*G+13), 6/(17-18*G), 48/(90*G-79),
        32/(19-18*G), 128/(17-6*G), 8/(54*G-49), 12/(83-90*G)]
edges = [(1,2,4),(1,5,4),(1,6,4),(2,3,4),(2,7,4),(5,10,4),(5,11,4),(5,13,4),(5,14,4),(6,12,4),(6,15,4),(3,4,4),(3,8,4),(7,16,4),
         (10,18,4),(10,19,4),(11,20,4),(13,21,4),(1,9,5),(5,17,5),(13,22,5)]
K = lambda r: sp.Matrix([[0, cat[r][1]], [1, cat[r][0]]])
A = lambda r: sp.Matrix([[1, cat[r][0].subs(n, 0)], [0, 1]])
def gauge(i, j, D):
    cs = []; U = sp.zeros(2, 2)
    for p in range(2):
        for q in range(2):
            cc = sp.symbols(f'u{p}{q}_0:{D+1}'); cs += list(cc)
            U[p, q] = sum(cc[t]*n**t for t in range(D+1))
    E = K(i)*U.subs(n, n+1) - U*K(j)
    eqs = []
    for e in E: eqs += sp.Poly(sp.expand(e), n).all_coeffs()
    Am, _ = sp.linear_eq_to_matrix(eqs, cs)
    for v in Am.nullspace():
        Uv = U.subs(dict(zip(cs, v)))
        if sp.expand(Uv.det()) != 0: return sp.simplify(Uv)
store = {}
for i1, j1, D in edges:
    i, j = i1-1, j1-1
    U = gauge(i, j, D)
    ident = sp.simplify(K(i)*U.subs(n, n+1) - U*K(j)) == sp.zeros(2, 2)
    d = sp.factor(U.det())
    bad = [int(r) for r in sp.Poly(sp.expand(d), n).ground_roots() if r.is_integer and r >= 1]
    W = A(j)*U.subs(n, 1).inv()*A(i).inv()
    img = (W[0,0]*vals[i] + W[0,1])/(W[1,0]*vals[i] + W[1,1])
    ok = sp.simplify(img - vals[j]) == 0
    print(f"row {j1} from row {i1}: identity {ident}; det U(n) != 0 for n >= 1: {not bad} (det = {d}); W(value {i1}) = value {j1}: {ok}")
    store[f"{i1}->{j1}"] = [[str(sp.factor(U[p, q])) for q in range(2)] for p in range(2)]
json.dump(store, open('catalan_gauges.json', 'w'), indent=1)
