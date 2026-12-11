# Independent check of an endpoint certificate, exact rational arithmetic in Q(s) = Q[s]/(p).
import pickle, sys, mpmath as mp
from fractions import Fraction as Fr
from field import Field
end=sys.argv[1]; C=pickle.load(open(f'{end}_CERT.pkl','rb'))
co=C['co']; F=Field(co); one=F.one()
E=[tuple(Fr(c) for c in k) for k in C['E01']]
mp.mp.dps=60
sreal={'alpha':'0.590989428670','beta':'0.406813081337'}[end]
r0=mp.re(min(mp.polyroots(co,maxsteps=300,extraprec=300),key=lambda r: abs(r-mp.mpf(sreal))))
real=lambda a: sum(mp.mpf(c.numerator)/c.denominator*r0**k for k,c in enumerate(a))
# 1. every element used lies strictly inside (0,1) at the real place
used=set()
for role,l in C['rels']:
    used.update([role[1]] if role[0]=='two' else list(role))
mind=min(min(real(E[i]),1-real(E[i])) for i in used)
# 2. rebuild every relation exactly from its roles, accumulate sum lam*relation and constant
acc={}; const=Fr(0)
def put(a,c):
    acc[a]=acc.get(a,Fr(0))+c
for role,l in C['rels']:
    l=Fr(l)
    if role[0]=='two':
        x=E[role[1]]; put(x,l); put(F.sub(one,x),l); const+=l
    else:
        x,y=E[role[0]],E[role[1]]; xy=F.mul(x,y); iom=F.inv(F.sub(one,xy))
        u=F.mul(F.mul(x,F.sub(one,y)),iom); v=F.mul(F.mul(y,F.sub(one,x)),iom)
        for t in (xy,u,v): assert 0<real(t)<1
        put(x,l); put(y,l); put(xy,-l); put(u,-l); put(v,-l)
# 3. target from the cross-ratios z_T, moved into (0,1) exactly
tgt={}; tc=Fr(0)
for z,c in C['zel']:
    z=tuple(Fr(t) for t in z); c=Fr(c); zr=real(z)
    if 0<zr<1: k,sg,cs=z,1,0
    elif zr<0: k,sg,cs=F.mul(z,F.inv(F.sub(z,one))),-1,0
    else: k,sg,cs=F.inv(z),-1,2
    tc+=c*cs; tgt[k]=tgt.get(k,Fr(0))+c*sg
keys=set(acc)|set(tgt)
diff=[k for k in keys if acc.get(k,Fr(0))!=tgt.get(k,Fr(0))]
print(end,': relations',len(C['rels']),' min distance of arguments from {0,1}:',mp.nstr(mind,5))
print('  sum(lambda*relations) == target exactly:', not diff)
print('  value = (target const + relation consts)/6 * pi^2 =', (tc+const)/6, '* pi^2   (certificate says', C['value'],')')
