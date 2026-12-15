"""Two explicit dotted-transfer image modules; no cochain projection."""
from check import C,R,refl,schur,decomp
from itertools import combinations
from sympy import Matrix
M=Matrix(C).T;Mi=M.inv()
def add(a,b):return tuple(x+y for x,y in zip(a,b))
P={w for w in R if min(Mi*Matrix(w))>=0}
def upper(u):
    return not any(add(r,t) in P and add(r,t) not in u for r in u for t in P)
I=frozenset([(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)])
assert I<=P and upper(I) and not any(add(a,b) in R for a,b in combinations(I,2))
assert tuple(sum(r[i] for r in I) for i in range(4))==(0,0,2,1)
O={I};todo=[I]
while todo:
    s=todo.pop()
    for i in range(4):
        t=frozenset(refl(w,i) for w in s)
        if t not in O:O.add(t);todo.append(t)
OP=sorted((s for s in O if s<=P),key=lambda s:sorted(s))
assert len(O)==192 and len(OP)==45
res={0:set(),2:set()}
for a,b in combinations(OP,2):
    k=len(a&b)
    if k in res and upper(a|b) and upper(a&b):
        w=tuple(sum(r[i] for r in a)+sum(r[i] for r in b) for i in range(4))
        res[k].add(w)
assert res=={0:{(0,0,1,6)},2:{(0,2,1,2)}}
p=schur((3,3,3));z=(0,0,0,0)
ranks={w:sum(c*decomp(z,cyc).get(w,0) for cyc,c in p.items()) for k in res for w in res[k]}
assert ranks=={(0,0,1,6):7,(0,2,1,2):10}
assert 306184-sum(ranks.values())==306167
print('Two spin-transfer image modules and scalar multiplicities:',ranks)
print('Dual-domain upper bound 306167; classical rank lower bound 352319')
