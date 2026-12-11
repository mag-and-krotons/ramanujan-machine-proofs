# Writes rmdata.b: the conjectures' polynomials as coefficient tables (data only; every check is done in B, rm.b).
import sympy as sp
n = sp.symbols('n')
polys = []          # (name, integer coefficient list low->high)
def P(name, expr):
    e = sp.Poly(sp.expand(expr), n)
    co = [int(c) for c in reversed(e.all_coeffs())]
    polys.append((name, co)); return len(polys) - 1
def frac(q):
    q = sp.Rational(q); return int(q.p), int(q.q)
lines = []
# 1. log 2
L = dict(a=P('log2 a', 3*n**2+7*n+4), b=P('log2 b', -2*n**2*(n+1)**2), r=P('log2 r', 2*(n+1)*(n+2)))
# 2. mixed zeta: c scaled to integer coefficients Cn = cs*c; H = HN/HD; alpha_j
mixed = [
 (4, n**4+(n+1)**4+2*(n**2+(n+1)**2), 2*n+1, 1, {2: -4, 4: -1}, 8, 2*n-1, {2: -4, 4: -1}, 8),
 (5, n**5+(n+1)**5+6*(n**3+(n+1)**3), 3*n**2+3*n+1, 1, {3: 3, 5: 1}, -9, 2*(3*n**2-3*n+1), {3: 3, 5: 1}, sp.Rational(-9, 2)),
 (5, n**5+(n+1)**5+6*(n**3+(n+1)**3)-4*(2*n+1), n**2+n+1, 1, {3: -1, 5: 1}, 1, 2*(n**2-n+1), {3: -1, 5: 1}, sp.Rational(1, 2)),
 (5, n**5+(n+1)**5+16*(n**3+(n+1)**3)-4*(2*n+1), 5*n**4+10*n**3+19*n**2+14*n+4, 4, {3: sp.Rational(11, 4), 5: 1},
     -(110*n**2-110*n+273), 16*(5*n**4-10*n**3+19*n**2-14*n+4), {3: sp.Rational(11, 4), 5: 1}, sp.Rational(-273, 64)),
 (7, n**7+(n+1)**7+8*(n**5+(n+1)**5)-8*(n**3+(n+1)**3)+4*(2*n+1), 2*n**2+2*n+1, 1, {3: -4, 7: 1}, 4, 2*n**2-2*n+1, {3: -4, 7: 1}, 4),
]
# target 1/CF = sum beta_j zeta(j) + beta0, read from the site's value:  -1/(z4+4z2-8) -> 8 - 4 z2 - z4, etc.
M = []
for d, a, c, cs, al, hn, hd, beta, beta0 in mixed:
    M.append(dict(d=d, a=P('mixed a', a), c=P('mixed c', c), cs=cs, al=al, hn=P('mixed HN', hn), hd=P('mixed HD', hd), beta=beta, beta0=beta0))
# 3. pi^2 rows: r = PP/PQ, R = RN/RM, A, x, 1/target = (t1 pi^2 + t0)/td
k = n
rows = {
 3: (3*n*(n+1)+1, -2*n**4+3*n**3, (n+1)*(2*n-1)*(n**2+5*n+2), n**2+3*n-2, sp.Rational(1,2), (k+1)*(2*k+1), 2*(k**2+3*k-2), 2, (1, 4, 16)),
 6: (n*(3*n+7)+3, -n**2*(n+2)*(2*n-1), (n+3)*(2*n+1), sp.Integer(1), sp.Rational(1,2), 2*k+1, 2*(k+2), 2, (1, -4, 16)),
 7: (n*(3*n+7)+3, -n**2*(n+2)*(2*n-3), (n+3)*(2*n-1)*(n**2+9*n+4), n**2+7*n-4, sp.Rational(1,4), k*(k+7)*(2*k+1), 4*(k+2)*(k**2+7*k-4), 2, (1, 0, 32)),
 8: (n*(3*n+11)+9, -n*(n+2)**2*(2*n-1), (n+3)*(2*n+1)*(n**2+9*n+12), n**2+7*n+4, sp.Rational(1,2), (2*k+1)*(k**2+7*k+8), 2*(k+2)*(k**2+7*k+4), 2, (1, -8, 16)),
 9: (n*(3*n+11)+9, -n*(n+2)**2*(2*n+1), (n+3)*(2*n+3), sp.Integer(1), sp.Rational(-1,2), -(2*k+3), 2*(k+2), 2, (-1, 12, 16)),
 10: (n*(3*n+15)+15, -n*(n+2)*(n+4)*(2*n+1), (n+5)*(2*n+3), sp.Integer(1), sp.Rational(-3,4), -3*(2*k**3+15*k**2+39*k+32), 4*(k+2)*(k+3)*(k+4), 2, (-3, 32, 32)),
 12: (n*(5*n+14)+10, -2*n**3*(2*n+3), 2*(n+1)*(2*n+5), sp.Integer(1), sp.Integer(1), 8*(k+1), 3*(2*k+3), 1, (1, -8, 18)),
}
R = []
for row, (a, b, pp, pq, A, rn, rm, x, (t1, t0, td)) in rows.items():
    R.append(dict(row=row, a=P(f'pi2 {row} a', a), b=P(f'pi2 {row} b', b), pp=P(f'pi2 {row} P', pp), pq=P(f'pi2 {row} Q', pq),
                  A=frac(A), rn=P(f'pi2 {row} RN', rn), rm=P(f'pi2 {row} RM', rm), x=x, t=(t1, t0, td)))
out = ['; rmdata: the conjectures as coefficient tables, written by gen.py (data only).', 'act rmload {',
       '  shares npoly nmix nrow LA LB LR', f'  npoly = {len(polys)}', f'  make PO {len(polys)}  make PD {len(polys)}',
       f'  make PC {sum(len(c) for _, c in polys)}']
o = 0
for i, (name, co) in enumerate(polys):
    out.append(f'  PO[{i}] = {o}  PD[{i}] = {len(co)-1}   ; {name}')
    for j, c in enumerate(co):
        out.append(f'  PC[{o+j}] = {c if c >= 0 else "0 - " + str(-c)}')
    o += len(co)
def s(v): return str(v) if v >= 0 else f'0 - {-v}'
out += [f'  LA = {L["a"]}  LB = {L["b"]}  LR = {L["r"]}']
out.append(f'  nmix = {len(M)}  make MX {len(M)*20}')
for i, m in enumerate(M):
    base = i*20
    vals = [m['d'], m['a'], m['c'], m['cs'], m['hn'], m['hd']]
    for j in range(8):
        q = sp.Rational(m['al'].get(j, 0)); vals += []
    out.append('  ' + '  '.join(f'MX[{base+j}] = {s(v)}' for j, v in enumerate(vals)))
    # alpha_j (j = 1..7) as num/den at base+6+2(j-1), base+7+2(j-1) -- only j=2..7 used; beta likewise checked equal
    al = []
    for j in range(1, 8):
        q = sp.Rational(m['al'].get(j, 0)); al.append((int(q.p), int(q.q)))
    out.append('  ' + '  '.join(f'MA[{7*i+j}] = {s(p)}  MD[{7*i+j}] = {q}' for j, (p, q) in enumerate(al)))
    bt = []
    for j in range(1, 8):
        q = sp.Rational(m['beta'].get(j, 0)); bt.append((int(q.p), int(q.q)))
    out.append('  ' + '  '.join(f'MB[{7*i+j}] = {s(p)}  ME[{7*i+j}] = {q}' for j, (p, q) in enumerate(bt)))
    b0 = sp.Rational(m['beta0']); out.append(f'  MB0[{i}] = {s(int(b0.p))}  ME0[{i}] = {int(b0.q)}')
out.insert(out.index(f'  nmix = {len(M)}  make MX {len(M)*20}')+1, f'  make MA {7*len(M)}  make MD {7*len(M)}  make MB {7*len(M)}  make ME {7*len(M)}  make MB0 {len(M)}  make ME0 {len(M)}')
out.append(f'  nrow = {len(R)}  make RW {len(R)*16}')
for i, r in enumerate(R):
    vals = [r['row'], r['a'], r['b'], r['pp'], r['pq'], r['A'][0], r['A'][1], r['rn'], r['rm'], r['x'], r['t'][0], r['t'][1], r['t'][2]]
    out.append('  ' + '  '.join(f'RW[{16*i+j}] = {s(v)}' for j, v in enumerate(vals)))
out.append('}')
open('rmdata.b', 'w').write('\n'.join(out) + '\n')
print(len(polys), 'polynomials written')

# ---- part 2: the gauge links (Catalan 21, pi^2 row 11 from row 3) ----
import json
G = sp.Symbol('G'); PI2 = sp.Symbol('pi2')
src = open('../verify_catalan.py').read()
exec(src[src.index('cat = ['):src.index('edges = [')])        # cat, vals
gj = json.load(open('../catalan_gauges.json'))
links = []   # (i, j, [u11,u12,u21,u22] poly ids (integer, common scale), det poly id, ai, bi, aj, bj, vi(num,den), vj(num,den), symbol)
def lin(v, sym):   # value p/q with p, q linear in sym -> ((p1, p0), (q1, q0)) integers
    num, den = sp.fraction(sp.together(v))
    pn, pd = sp.Poly(num, sym), sp.Poly(den, sym)
    c = [pn.coeff_monomial(sym), pn.coeff_monomial(1), pd.coeff_monomial(sym), pd.coeff_monomial(1)]
    l = sp.ilcm(*[sp.Rational(x).q for x in c]); c = [int(sp.Rational(x)*l) for x in c]
    return c
crow = [(P(f'cat {r+1} a', cat[r][0]), P(f'cat {r+1} b', cat[r][1])) for r in range(22)]
def addlink(i, j, U, ai, bi, aj, bj, vi, vj, sym):
    U = sp.Matrix(U)
    den = sp.ilcm(*[sp.Rational(c).q for e in U for c in sp.Poly(sp.expand(e), n).all_coeffs()])
    U = (U*den).applyfunc(sp.expand)
    ids = [P(f'U{i}->{j} {t}', U[t//2, t % 2]) for t in range(4)]
    d = P(f'det U{i}->{j}', sp.factor(U.det()))
    links.append((i, j, ids, d, ai, bi, aj, bj, lin(vi, sym), lin(vj, sym), 0 if sym == G else 1))
for key, U in gj.items():
    i, j = map(int, key.split('->'))
    Um = [[sp.sympify(U[p][q], locals={'n': n}) for q in range(2)] for p in range(2)]
    addlink(i, j, Um, crow[i-1][0], crow[i-1][1], crow[j-1][0], crow[j-1][1], vals[i-1].subs(sp.Symbol('G'), G), vals[j-1].subs(sp.Symbol('G'), G), G)
U11 = [[-n**3/2, n**3*(-2*n**2-7*n+15)/2], [n/2+2, n**3+sp.Rational(15, 2)*n**2+sp.Rational(13, 2)*n+2]]
a3 = P('pi2 3 a (link)', 3*n*(n+1)+1); b3 = P('pi2 3 b (link)', -2*n**4+3*n**3)
a11 = P('pi2 11 a', n*(3*n+9)+7); b11 = P('pi2 11 b', -(n+1)**3*(2*n-3))
addlink(3, 11, U11, a3, b3, a11, b11, 16/(PI2+4), (16+3*PI2)/(16-PI2), PI2)
out2 = ['act rmload2 {', '  shares nlink', f'  nlink = {len(links)}  make LK {len(links)*24}']
for t, (i, j, ids, d, ai, bi, aj, bj, vi, vj, sy) in enumerate(links):
    vals_ = [i, j] + ids + [d, ai, bi, aj, bj] + vi + vj + [sy]
    out2.append('  ' + '  '.join(f'LK[{24*t+q}] = {s(v)}' for q, v in enumerate(vals_)))
out2.append('}')
# rewrite rmdata.b with all polynomials (part 1 + part 2)
out = ['; rmdata: the conjectures as coefficient tables, written by gen.py (data only).', 'act rmload {',
       '  shares npoly nmix nrow LA LB LR', f'  npoly = {len(polys)}', f'  make PO {len(polys)}  make PD {len(polys)}',
       f'  make PC {sum(len(c) for _, c in polys)}']
o = 0
for i_, (name, co) in enumerate(polys):
    out.append(f'  PO[{i_}] = {o}  PD[{i_}] = {len(co)-1}   ; {name}')
    for j_, c_ in enumerate(co):
        out.append(f'  PC[{o+j_}] = {s(c_)}')
    o += len(co)
part1 = open('rmdata.b').read().split('\n')
start = next(q for q, l in enumerate(part1) if l.startswith('  LA = '))
out += [l for l in part1[start:] if l != '}' and l.strip()]
out.append('}')
open('rmdata.b', 'w').write('\n'.join(out + out2) + '\n')
print(len(polys), 'polynomials;', len(links), 'links')
