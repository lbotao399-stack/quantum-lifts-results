"""Exhaust the intersection-two Weyl-orbit pair witness family for F4.

No stronger rank bound is claimed. The two maximal dominant output
weights have already been used. The additional dominant weight
(0,3,0,1) lies one third and one fourth simple root below the previously
certified highest type (0,2,1,2); its one witness cannot by itself
force a further independent type. This is an exhaustion of this
particular witness family, not the full second-transfer image.

All 1152 unordered input pairs are checked by two literal exterior
sign implementations. There are 1008 distinct output words. No
projection or new restricted native source is used. Both compatibility
rows and both homogeneous dual directions remain in the unsolved
658488-by-5584247 augmented row-space problem. The earlier F4
rank lower bound 352374 remains unchanged.
"""
from collections import Counter
from itertools import combinations
from functools import cache
from sympy import Matrix
from check import C,R,refl
A=frozenset([(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)])
O={A};todo=[A]
while todo:
    s=todo.pop()
    for i in range(4):
        t=frozenset(refl(w,i) for w in s)
        if t not in O:O.add(t);todo.append(t)
assert len(O)==192
pairs={(a|b,a&b) for a,b in combinations(O,2) if len(a&b)==2}
def weight(a,b):return tuple(sum(x[i] for x in a)+sum(x[i] for x in b) for i in range(4))
c=Counter(weight(a,b) for a,b in pairs)
assert len(pairs)==1008
assert {w:n for w,n in c.items() if min(w)>=0}=={(0,2,1,2):1,(0,3,0,1):1,(2,0,0,6):1}
M=Matrix(C).T;Mi=M.inv()
M=tuple(map(tuple,M.tolist()));Mi=tuple(map(tuple,Mi.tolist()))
def mat(m,w):return tuple(int(sum(a*b for a,b in zip(row,w))) for row in m)
@cache
def rc(w):return mat(Mi,w)
@cache
def dc(w):return mat(M,w)
D={rc(w):n for w,n in c.items() if min(w)>=0}
def dom(x,y):return all(a>=b for a,b in zip(x,y))
assert {dc(w) for w in D if not any(v!=w and dom(v,w) for v in D)}=={(0,2,1,2),(2,0,0,6)}
assert tuple(a-b for a,b in zip(rc((0,2,1,2)),rc((0,3,0,1))))==(0,0,1,1)
idx={r:i for i,r in enumerate(sorted(R))}
def word(a,b):return tuple(sorted(idx[r] for r in a))+tuple(sorted(idx[r]+48 for r in b))
def step(d):
    out=Counter()
    for w,v in d.items():
        for i,x in enumerate(w):
            if x<48 or x-48 in w:continue
            t=x-48;k=sum(q<t for q in w)
            out[tuple(sorted(w[:i]+w[i+1:]+(t,)))]+=v*(-1)**(i-k)
    return {w:v for w,v in out.items() if v}
def mask(a,b):return sum(1<<idx[x] for x in a)+sum(1<<(48+idx[x]) for x in b)
def bitstep(d):
    out=Counter()
    for w,v in d.items():
        for i in range(48):
            if w>>i&1 or not(w>>(i+48)&1):continue
            between=((1<<(i+48))-1)^((1<<(i+1))-1)
            out[w^(1<<i)^(1<<(i+48))]+=v*(-1)**((w&between).bit_count())
    return {w:v for w,v in out.items() if v}
n=0
for a,b in combinations(O,2):
    if len(a&b)!=2:continue
    n+=1;z=step(step({word(a,b):1,word(b,a):1}));q=bitstep(bitstep({mask(a,b):1,mask(b,a):1}))
    assert len(z)==1 and abs(z[word(a|b,a&b)])==4 and q=={mask(a|b,a&b):z[word(a|b,a&b)]}
assert n==1152
print('1152 input pairs; 1008 output words; 3 dominant weights; 2 previously known maximal weights; all signs agree.')
