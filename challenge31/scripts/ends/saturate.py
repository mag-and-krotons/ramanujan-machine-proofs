# For each prime l <= bound: residue characters x^((q-1)/l) mod q at degree-1 primes (q, s-r), q = 1 mod l.
# Full column rank over F_l  =>  no product of the generators is an l-th power  (exact).
import sys, pickle, sympy as sp
end=sys.argv[1]; bound=int(sys.argv[2])
co,basis,U,coords,den,reg=pickle.load(open(f'{end}_units.pkl','rb'))
gens=[list(b) for b in basis]
def froots(q):
    f=lambda x: sum(c*pow(x,len(co)-1-i,q) for i,c in enumerate(co))%q
    return [r for r in range(q) if f(r)==0]
def ev(g,r,q): return sum(c*pow(r,k,q) for k,c in enumerate(g))%q
def rank_mod(M,l):
    M=[row[:] for row in M]; rk=0; cols=len(M[0]) if M else 0
    for c in range(cols):
        piv=next((i for i in range(rk,len(M)) if M[i][c]%l),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]; inv=pow(M[rk][c],-1,l)
        M[rk]=[(x*inv)%l for x in M[rk]]
        for i in range(len(M)):
            if i!=rk and M[i][c]%l:
                f=M[i][c]; M[i]=[(a-f*b)%l for a,b in zip(M[i],M[rk])]
        rk+=1
    return rk
bad=[]
for l in sp.primerange(2,bound+1):
    G=gens+([[-1]+[0]*(len(co)-2)] if l==2 else [])
    need=len(G); rows=[]
    q=1
    while len(rows)<need+8:
        q+=l
        if not sp.isprime(q): continue
        for r in froots(q):
            vals=[ev(g,r,q) for g in G]
            if any(v==0 for v in vals): continue
            # primitive l-th root of unity mod q and discrete log of chi
            gq=sp.primitive_root(q); z=pow(gq,(q-1)//l,q)
            tab={pow(z,k,q):k for k in range(l)}
            rows.append([tab[pow(v,(q-1)//l,q)] for v in vals])
    rk=rank_mod(rows,l)
    if rk<need: bad.append(l)
print('primes l <=',bound,'where saturation is NOT proved:',bad if bad else 'none')
