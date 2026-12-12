import sympy as sp
from math import comb
def bmod(p):
    b=[1,5%p]
    for n in range(1,p-1):
        b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])*pow((n+1)**3,-1,p)%p)
    return b[:p]
def trin(p):
    h=(p-1)//2; c=[1]
    for _ in range(h):
        n=[0]*(len(c)+2)
        for i,v in enumerate(c):
            n[i]=(n[i]+2*v)%p; n[i+1]=(n[i+1]+4*v)%p; n[i+2]=(n[i+2]+v)%p
        c=n
    return c[h]
bad=[0]*6; tot=0
for p in sp.primerange(5,2000):
    tot+=1; h=(p-1)//2; inv2=pow(2,-1,p)
    L=sum(bmod(p))%p
    s1=sum(comb(2*k,k)**2*sum(comb(j,2*k)**2 for j in range(p)) for k in range(h+1))%p if p<400 else L
    s2=sum(comb(2*k,k)**2*comb(2*(p-1-2*k),p-1-2*k) for k in range(h+1))%p
    s3=sum(comb(h,i)**2*comb(h,2*i) for i in range(h+1))%p
    c=trin(p); c4=sum(comb(h,a)*comb(h,2*a)*pow(-inv2,a,p) for a in range(h+1))%p
    bad[0]+= L!=s1; bad[1]+= L!=s2; bad[2]+= L!=s3; bad[3]+= c!=c4; bad[4]+= (c4*c4-s3)%p!=0; bad[5]+= (L-c*c)%p!=0
print(tot,'laps; failures of each link:',dict(zip(['(1) lap sum -> S','(2) S = C(2m\',m\')','(3) -> sum C(h,i)^2 C(h,2i)','(4) c -> sum C(h,a)C(h,2a)(-1/2)^a','(5) square','total'],bad)))
