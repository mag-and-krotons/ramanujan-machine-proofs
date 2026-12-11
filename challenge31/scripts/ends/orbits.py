import pickle, sys
from field import Field
end=sys.argv[1]; src=sys.argv[2]; out=sys.argv[3]
co,exc=pickle.load(open(src,'rb')); F=Field(co); one=F.one()
S=set(); L=[]
for a in exc:
    if a in S: continue
    b=F.sub(one,a); ia=F.inv(a); ib=F.inv(b)
    for o in (a,b,ia,ib,F.sub(one,ia),F.sub(one,ib)):
        if o not in S: S.add(o); L.append(o)
pickle.dump((co,L),open(out,'wb')); print('orbit-closed:',len(L))
