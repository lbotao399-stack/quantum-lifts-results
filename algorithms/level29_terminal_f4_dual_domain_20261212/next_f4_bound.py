"""Literal fourth transfer weight witnesses and direct scalar character check."""
from collections import Counter,defaultdict
from itertools import combinations,product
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
def rc(w):return mat(Mi,w)
def dc(w):return mat(M,w)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
Z=(0,)*4;rho=(1,)*4;mu=(0,0,3,2)
D=[(rc(sub(rho,v)),s) for v,s in orbit(rho).items()]
assert len(D)==1152
with TemporaryDirectory() as d:
    exe=Path(d)/'chars'
    run(['g++','-O3','-std=c++17',str(Path(__file__).with_name('f4_chars.cpp')),'-o',str(exe)],check=True)
    raw=run([str(exe)],input='\n'.join(' '.join(map(str,rc(r))) for r in sorted(R)),text=True,capture_output=True,check=True).stdout
S={};E8={};out=S
for line in raw.splitlines():
    if line.startswith('E8'):out=E8
    elif not line.startswith(('S','END')):
        *w,v=map(int,line.split());out[tuple(w)]=v
assert sum(S.values())==321034823460 and sum(E8.values())==comb(52,8)==752538150
@cache
def mult(chname,w):
    ch=S if chname=='S' else E8;r=rc(w)
    return sum(s*ch.get(add(r,d),0) for d,s in D)
# Any irreducible contributing weight mu must dominate it. Enumerate the entire exterior-eight weight character.
labels={dc(r):mult('E8',dc(r)) for r in E8 if min(dc(r))>=0 and min(sub(r,rc(mu)))>=0}
labels={w:m for w,m in labels.items() if m}
assert labels=={(0,0,1,6):1,(1,1,0,4):1,(1,1,1,2):1,(0,0,3,2):1}
# Kostant partitions; only differences below these four highest weights are needed.
P=sorted(rc(w) for w in R if min(rc(w))>=0)
assert len(P)==24
@cache
def partition(i,d):
    if min(d)<0:return 0
    if i==len(P):return int(d==Z)
    return partition(i+1,d)+partition(i,sub(d,P[i]))
def weightmult(w):return sum(s*partition(0,sub(rc(sub(v,rho)),rc(mu))) for v,s in orbit(add(w,rho)).items())
table={w:(weightmult(w),mult('S',w)) for w in labels}
assert table=={(0,0,1,6):(1,7),(1,1,0,4):(2,51),(1,1,1,2):(2,118),(0,0,3,2):(1,53)}
# Independent scalar extraction using the inherited complete Adams-character path.
for w in list(labels)+[(0,2,1,2)]:
    assert mult('S',w)==sum(c*decomp(Z,cyc).get(w,0) for cyc,c in schur((3,3,3)).items())
assert mult('S',(0,2,1,2))==10
I=frozenset([(1,0,0,0),(0,-1,2,0),(0,0,0,1),(-1,1,0,0)])
O={I};todo=[I]
while todo:
    s=todo.pop()
    for i in range(4):
        t=frozenset(refl(w,i) for w in s)
        if t not in O:O.add(t);todo.append(t)
assert len(O)==192
words={}
for a,b in combinations(O,2):
    if not a&b and tuple(sum(r[i] for r in a|b) for i in range(4))==mu:words[a|b]=(a,b)
assert len(words)==3
# Independent literal odd insertion signs for the three fourth-transfer words.
idx={r:i for i,r in enumerate(sorted(R))}
def word(a,b):return tuple(sorted(idx[r] for r in a))+tuple(sorted(idx[r]+48 for r in b))
def raise1(d):
    out=Counter()
    for w,v in d.items():
        for i,x in enumerate(w):
            if x<48 or x-48 in w:continue
            t=x-48;k=sum(a<t for a in w)
            out[tuple(sorted(w[:i]+w[i+1:]+(t,)))]+=v*(-1)**(i-k)
    return {w:v for w,v in out.items() if v}
for u,(a,b) in words.items():
    d={word(a,b):1,word(b,a):1}
    for _ in range(4):d=raise1(d)
    assert len(d)==1 and abs(d[word(u,[])])==48
# The previous (0,0,1,6) highest image supplies at most one of the three weight directions.
# Every remaining irrep costs at least 51/2 scalar copies per unit of mu weight.
assert all(2*s>=51*m for w,(m,s) in table.items() if w!=(0,0,1,6))
assert 306184-7-10-51==306116 and 658486-306116==352370
print('Complete exterior-eight dominating labels:',table)
print('Three literal weight witnesses, extra 51 independent scalar-paired equations; total 68; dual bound 306116, rank lower bound 352370')
