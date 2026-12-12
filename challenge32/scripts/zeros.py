# Zero sets Z_p = { r < p : p | b_r } of Apery's b_r = sum_k C(r,k)^2 C(r+k,k)^2, read on the cycle of p residues.
import sympy as sp
from collections import Counter
def bmod(p):
    # b_r mod p for r < p by the recurrence (n+1)^3 b_{n+1} = (34n^3+51n^2+27n+5) b_n - n^3 b_{n-1}
    b=[1,5%p]
    for n in range(1,p-1):
        b.append(((34*n**3+51*n**2+27*n+5)*b[n]-n**3*b[n-1])*pow((n+1)**3,-1,p)%p)
    return b[:p]
sizes=Counter(); mirror_ok=0; tot=0; pos=Counter(); rows=[]
for p in sp.primerange(5,3000):
    b=bmod(p); Z=[r for r in range(p) if b[r]==0]
    tot+=1; mirror_ok+= all((p-1-r) in Z for r in Z)
    sizes[len(Z)]+=1
    for r in Z: pos[round(12*r/(p-1))]+=1          # position on a twelve-step lap
    if p<120: rows.append((p,Z))
print('primes',tot,' mirror r <-> p-1-r holds for',mirror_ok)
print('|Z_p| distribution:',sorted(sizes.items()))
print('positions of zeros on a 12-step lap (12 r/(p-1) rounded):',sorted(pos.items()))
for p,Z in rows: print(p,Z, ' center (p-1)/2 =',(p-1)//2)
