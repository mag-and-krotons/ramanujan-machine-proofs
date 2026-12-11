#!/usr/bin/env python3
"""Standalone check of an endpoint certificate for Challenge 3.1 (needs only Python 3 and mpmath).
   usage: python3 verify_certificate.py alpha_certificate.json   (or beta_certificate.json)
Exact arithmetic in Q(s) = Q[s]/(p(s)); floating point is used only to place real numbers relative to 0 and 1."""
import json, sys
from fractions import Fraction as Fr
import mpmath as mp
C = json.load(open(sys.argv[1]))
p = [Fr(c) for c in C['field_polynomial_high_to_low']]; n = len(p) - 1
def red(a):
    a = list(a) + [Fr(0)] * max(0, n - len(a))
    for i in range(len(a) - 1, n - 1, -1):
        c = a[i]
        if c:
            for j in range(n + 1): a[i - n + j] -= c * p[n - j]
    return tuple(a[:n])
def mul(a, b):
    r = [Fr(0)] * (2 * n)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] += x * y
    return red(r)
one = tuple([Fr(1)] + [Fr(0)] * (n - 1))
sub = lambda a, b: tuple(x - y for x, y in zip(a, b))
def inv(a):
    cols = [mul(a, tuple(Fr(1) if k == i else Fr(0) for k in range(n))) for i in range(n)]
    A = [[cols[j][i] for j in range(n)] + [Fr(1) if i == 0 else Fr(0)] for i in range(n)]
    for c in range(n):
        r = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[r] = A[r], A[c]
        pv = A[c][c]; A[c] = [x / pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return tuple(A[i][n] for i in range(n))
E = {int(k): tuple(Fr(c) for c in v) for k, v in C['elements_low_to_high_coefficients'].items()}
mp.mp.dps = 60
guess = {12: '0.590989428670', 16: '0.406813081337'}[n]
r0 = mp.re(min(mp.polyroots([int(c) for c in p], maxsteps=300, extraprec=300), key=lambda r: abs(r - mp.mpf(guess))))
real = lambda a: sum(mp.mpf(c.numerator) / c.denominator * r0 ** k for k, c in enumerate(a))
acc, const, mind = {}, Fr(0), mp.mpf(1)
def put(a, c): acc[a] = acc.get(a, Fr(0)) + c
def inside(a):
    global mind
    v = real(a); assert 0 < v < 1; mind = min(mind, v, 1 - v)
for R in C['relations']:
    l = Fr(R['coefficient'])
    if R['type'].startswith('two'):
        x = E[R['x']]; inside(x); put(x, l); put(sub(one, x), l); const += l
    else:
        x, y = E[R['x']], E[R['y']]; xy = mul(x, y); iom = inv(sub(one, xy))
        u = mul(mul(x, sub(one, y)), iom); v = mul(mul(y, sub(one, x)), iom)
        for t in (x, y, xy, u, v): inside(t)
        put(x, l); put(y, l); put(xy, -l); put(u, -l); put(v, -l)
tgt, tc = {}, Fr(0)
for T in C['target_cross_ratios']:
    z = tuple(Fr(c) for c in T['z_low_to_high']); c = Fr(T['weight']); zr = real(z)
    if 0 < zr < 1: k, sg, cs = z, 1, 0
    elif zr < 0: k, sg, cs = mul(z, inv(sub(z, one))), -1, 0
    else: k, sg, cs = inv(z), -1, 2
    tc += c * cs; tgt[k] = tgt.get(k, Fr(0)) + c * sg
ok = all(acc.get(k, Fr(0)) == tgt.get(k, Fr(0)) for k in set(acc) | set(tgt))
print('relations:', len(C['relations']), ' smallest distance of an argument from {0,1}:', mp.nstr(mind, 4))
print('sum of relations equals the endpoint sum exactly:', ok)
print('endpoint value = %s * pi^2   (certificate states %s)' % ((tc + const) / 6, C['value_over_pi2']))
