"""Full second-transfer image of the known 192-word F4 Weyl orbit pair family.

This is a rank of an explicit witness family in the literal exterior
codomain, NOT the entire transfer rank or a scalar-paired rank. No
projection, cochain truncation, augmented membership or score claim.
"""
from collections import Counter,defaultdict
from itertools import combinations
from math import gcd
from check import C,R,refl,orbit
I=frozenset([(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)])
O={I};todo=[I]
while todo:
    s=todo.pop()
    for i in range(4):
        t=frozenset(refl(w,i) for w in s)
        if t not in O:O.add(t);todo.append(t)
assert len(O)==192
idx={r:i for i,r in enumerate(sorted(R))}
def mask(a,b):return sum(1<<idx[x] for x in a)+sum(1<<(48+idx[x]) for x in b)
def word(a,b):return tuple(sorted(idx[r] for r in a))+tuple(sorted(idx[r]+48 for r in b))
def step(d):
    out=Counter()
    for w,v in d.items():
        x=(w>>48)&~w
        while x:
            bit=x&-x;x-=bit;i=bit.bit_length()-1
            between=((1<<(i+48))-1)^((1<<(i+1))-1)
            out[w^(1<<i)^(1<<(i+48))]+=v*(-1)**((w&between).bit_count())
    return {w:v for w,v in out.items() if v}
def tstep(d):
    out=Counter()
    for w,v in d.items():
        for i,x in enumerate(w):
            if x<48 or x-48 in w:continue
            t=x-48;k=sum(q<t for q in w)
            out[tuple(sorted(w[:i]+w[i+1:]+(t,)))]+=v*(-1)**(i-k)
    return {w:v for w,v in out.items() if v}
cols=defaultdict(list);hist=Counter();count=0
for a,b in combinations(sorted(O,key=lambda s:sorted(s)),2):
    count+=1
    w=tuple(sum(x[i] for x in a)+sum(x[i] for x in b) for i in range(4))
    z=step(step({mask(a,b):1,mask(b,a):1}));q=tstep(tstep({word(a,b):1,word(b,a):1}))
    assert z=={sum(1<<i for i in t):v for t,v in q.items()}
    if z:cols[w].append(z);hist[len(a&b)]+=1
assert count==18336 and hist=={0:12960,1:3840,2:1152} and len(cols)==9337
def rank(cs,p=0):
    basis={}
    for c in cs:
        a={k:v%p if p else v for k,v in c.items() if (v%p if p else v)}
        while a:
            k=min(a);v=a[k]
            if k not in basis:
                if p:a={t:x*pow(v,-1,p)%p for t,x in a.items()}
                else:
                    g=gcd(*a.values());a={t:x//g for t,x in a.items()}
                basis[k]=a;break
            b=basis[k];s=b[k]
            if p:s=1
            else:
                g=gcd(s,v);s//=g;v//=g
                if s!=1:a={t:x*s for t,x in a.items()}
            for t,x in b.items():
                y=a.get(t,0)-v*x
                if p:y%=p
                if y:a[t]=y
                elif t in a:del a[t]
            if not p and a:
                g=gcd(*a.values())
                if g>1:a={t:x//g for t,x in a.items()}
    return len(basis)
ranks={w:rank(c) for w,c in cols.items()}
assert ranks=={w:rank(c,1000003) for w,c in cols.items()}=={w:rank(c,1000033) for w,c in cols.items()}
assert all(ranks.get(v)==n for w,n in ranks.items() for v in orbit(w))
Doms={w:n for w,n in ranks.items() if min(w)>=0}
assert sum(ranks.values())==17784 and len(Doms)==39 and max(ranks.values())==96
print('18336 distinct unordered pairs; nonzero pairs by overlap',hist)
print('9337 weight blocks; exact witness-family rank 17784; 39 dominant weights')
print(sorted(Doms.items()))
