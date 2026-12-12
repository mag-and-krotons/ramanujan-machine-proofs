import sympy as sp
def bmod(p):
    b=[1,5%p]
    for n in range(1,p-1):
        b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])*pow((n+1)**3,-1,p)%p)
    return b[:p]
def trin(p):            # [t^h] (t^2+4t+2)^h mod p
    h=(p-1)//2; c=[1]
    for _ in range(h):
        n=[0]*(len(c)+2)
        for i,v in enumerate(c):
            n[i]=(n[i]+2*v)%p; n[i+1]=(n[i+1]+4*v)%p; n[i+2]=(n[i+2]+v)%p
        c=n
    return c[h]
ok=tot=0
for p in sp.primerange(5,3000):
    tot+=1; ok+= (sum(bmod(p))-trin(p)**2)%p==0
print('whole-lap sum of b_r == ([t^h](t^2+4t+2)^h)^2 on',ok,'of',tot,'laps below 3000')
# the pairing table on small laps
def C(n,k,p,F,IF):
    return 0 if k<0 or k>n else F[n]*IF[k]*IF[n-k]%p
for p in [11,13,17,19]:
    F=[1]*(3*p)
    for i in range(1,3*p): F[i]=F[i-1]*i%p
    IF=[pow(f,-1,p) if f else 0 for f in F]
    h=(p-1)//2
    def u(r,k):  # C(r,k)C(r+k,k) mod p, r<p, as the integer binomials
        from math import comb
        return comb(r,k)*comb(r+k,k)%p
    G=[[sum(u(r,k)*u(r,l) for r in range(p))%p for l in range(h+1)] for k in range(h+1)]
    print('p=%d h=%d  nonzero entries (k,l):'%(p,h),[(k,l,G[k][l] if G[k][l]<=p//2 else G[k][l]-p) for k in range(h+1) for l in range(h+1) if G[k][l]])
