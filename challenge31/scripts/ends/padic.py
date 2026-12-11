import sympy as sp
def roots_mod(coeffs, p):
    f=lambda x: sum(c*pow(x,len(coeffs)-1-i,p) for i,c in enumerate(coeffs))%p
    df=lambda x: sum(c*(len(coeffs)-1-i)*pow(x,len(coeffs)-2-i,p) for i,c in enumerate(coeffs[:-1]))%p
    return [r for r in range(p) if f(r)==0 and df(r)!=0]
def hensel(coeffs, p, r, k):
    # coeffs high->low ints; lift simple root r mod p to mod p^k
    mod=p
    f=lambda x,m: sum(c*pow(x,len(coeffs)-1-i,m) for i,c in enumerate(coeffs))%m
    df=lambda x,m: sum(c*(len(coeffs)-1-i)*pow(x,len(coeffs)-2-i,m) for i,c in enumerate(coeffs[:-1]))%m
    for _ in range(k):
        mod2=mod*p
        r=(r - f(r,mod2)*pow(df(r,mod2),-1,mod2))%mod2; mod=mod2
        if mod>=p**k: break
    return r, p**k
def val(a, p, rl, pk):
    # a: tuple of Fractions low->high; valuation at prime (p, s-r) unramified degree 1
    from fractions import Fraction
    import math
    den=1
    for c in a: den=den*c.denominator//math.gcd(den,c.denominator)
    num=sum(int(c*den)*pow(rl,k,pk) for k,c in enumerate(a))%pk
    vd=0
    while den%p==0: den//=p; vd+=1
    if num==0: return 10**6
    v=0
    while num%p==0: num//=p; v+=1
    return v-vd
