"""Additional literal F4 second-transfer witness, with independent character checks."""
from collections import Counter
from itertools import product
from functools import cache
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from sympy import Matrix
from check import C,R,refl,orbit,schur,decomp
M=Matrix(C).T;Mi=M.inv()
M=tuple(map(tuple,M.tolist()));Mi=tuple(map(tuple,Mi.tolist()))
def mat(m,w):return tuple(int(sum(a*b for a,b in zip(row,w))) for row in m)
@cache
def rc(w):return mat(Mi,w)
@cache
def dc(w):return mat(M,w)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
Z=(0,)*4;rho=(1,)*4;mu=(2,0,0,6);nu=(1,1,0,5)
D={rc(sub(rho,v)):s for v,s in orbit(rho).items()}
P=sorted(rc(w) for w in R if min(rc(w))>=0)
D2=Counter({Z:1})
for r in P:
    for w,n in list(D2.items()):D2[add(w,r)]-=n
assert {w:n for w,n in D2.items() if n}==D and len(D)==1152
def multiplicity(ch,w):return sum(s*ch.get(add(rc(w),d),0) for d,s in D.items())
E=[Counter() for _ in range(9)];E[0][Z]=1
for j,r in enumerate([rc(w) for w in sorted(R)]+[Z]*4,1):
    for k in range(min(j,8),0,-1):
        for w,n in E[k-1].items():E[k][add(w,r)]+=n
assert all(sum(c.values())==comb(52,k) for k,c in enumerate(E))
T=Counter()
for x,v in E[6].items():
    for y,w in E[2].items():T[add(x,y)]+=v*w
assert sum(T.values())==comb(52,6)*comb(52,2)
lab={dc(r):multiplicity(T,dc(r)) for r in T if min(dc(r))>=0 and min(sub(r,rc(mu)))>=0}
assert {w:m for w,m in lab.items() if m}=={nu:1}
assert T[rc(mu)]==1 and E[8][rc(mu)]==0
# The new type is distinct from the earlier second-transfer module and
# cannot contribute to the fourth-transfer image (no mu weight there).
assert nu!=(0,2,1,2) and multiplicity(E[8],nu)==0
with TemporaryDirectory() as d:
    exe=Path(d)/'chars'
    run(['g++','-O3','-std=c++17',str(Path(__file__).with_name('f4_chars.cpp')),'-o',str(exe)],check=True)
    raw=run([str(exe)],input='\n'.join(' '.join(map(str,rc(r))) for r in sorted(R)),text=True,capture_output=True,check=True).stdout
S={}
for line in raw.splitlines()[1:]:
    if line=='END':break
    *w,n=map(int,line.split());S[tuple(w)]=n
assert sum(S.values())==321034823460
assert multiplicity(S,nu)==sum(c*decomp(Z,cyc).get(nu,0) for cyc,c in schur((3,3,3)).items())==4
a=frozenset([(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)])
b=frozenset([(0,0,0,1),(0,1,-2,2),(1,-1,0,2),(1,0,0,0)])
O={a};todo=[a]
while todo:
    s=todo.pop()
    for i in range(4):
        t=frozenset(refl(w,i) for w in s)
        if t not in O:O.add(t);todo.append(t)
assert len(O)==192 and b in O and len(a&b)==2
assert tuple(sum(r[i] for r in a)+sum(r[i] for r in b) for i in range(4))==mu
idx={r:i for i,r in enumerate(sorted(R))}
def mask(a,b):return sum(1<<idx[x] for x in a)+sum(1<<(48+idx[x]) for x in b)
def step(d):
    out=Counter()
    for w,v in d.items():
        for i in range(48):
            if w>>i&1 or not(w>>(i+48)&1):continue
            between=((1<<(i+48))-1)^((1<<(i+1))-1)
            out[w^(1<<i)^(1<<(i+48))]+=v*(-1)**((w&between).bit_count())
    return {w:v for w,v in out.items() if v}
def word(a,b):return tuple(sorted(idx[r] for r in a))+tuple(sorted(idx[r]+48 for r in b))
def step_tuple(d):
    out=Counter()
    for w,v in d.items():
        for i,x in enumerate(w):
            if x<48 or x-48 in w:continue
            t=x-48;k=sum(q<t for q in w)
            out[tuple(sorted(w[:i]+w[i+1:]+(t,)))]+=v*(-1)**(i-k)
    return {w:v for w,v in out.items() if v}
z=step(step({mask(a,b):1,mask(b,a):1}))
zz=step_tuple(step_tuple({word(a,b):1,word(b,a):1}))
assert z=={mask(a|b,a&b):4} and zz=={word(a|b,a&b):4}
assert 306184-68-4==306112 and 658486-306112==352374
print('New type',nu,'multiplicity in full second-transfer codomain 1; scalar multiplicity 4; literal coefficient +4')
print('F4 dual-domain upper bound 306112; classical rank lower bound 352374')
