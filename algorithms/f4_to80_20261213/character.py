"""Exact F4 scalar characters in the original Dynkin convention.

The helper definitions are copied without arithmetic changes from the public
PR18 check.py at commit 1a38a0eeb38870d38415a79ce0645cbd1330f1de,
SHA256 1bf294a29e614fe84f8f1d3e426e5a79748e4ddf75cde683f789175b397da0a1.
The production calculation originally imported that file. This standalone
copy removes the dependency on its unrelated, still-draft bounds.
Independent verification uses an exterior-character determinant instead.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations

C=((2,-1,0,0),(-1,2,-2,0),(0,-1,2,-1),(0,0,-1,2))
def refl(w,i):return tuple(x-w[i]*y for x,y in zip(w,C[i]))
R=set(C);todo=list(R)
while todo:
    w=todo.pop()
    for i in range(4):
        v=refl(w,i)
        if v not in R:R.add(v);todo.append(v)
assert len(R)==48
@cache
def chamber(w):
    s=1
    while 0 not in w:
        if min(w)>0:return s,tuple(x-1 for x in w)
        i=next(i for i,x in enumerate(w) if x<0);w=refl(w,i);s=-s
    return 0,(0,)*4
@cache
def mul(w,k):
    a=Counter({w:4})
    for r in R:
        s,v=chamber(tuple(x+1+k*y for x,y in zip(w,r)));a[v]+=s
    return tuple((v,n) for v,n in a.items() if n)
@cache
def decomp(w,cyc):
    if not cyc:return {w:1}
    a=Counter()
    for v,c in decomp(w,cyc[1:]).items():
        for u,n in mul(v,cyc[0]):a[u]+=c*n
    return {v:n for v,n in a.items() if n}
@cache
def h(n):
    if n<0:return {}
    if n==0:return {():Fraction(1)}
    a=Counter()
    for k in range(1,n+1):
        for cyc,c in h(n-k).items():a[tuple(sorted(cyc+(k,)))]+=c/n
    return dict(a)
def times(a,b):
    out=Counter()
    for x,c in a.items():
        for y,d in b.items():out[tuple(sorted(x+y))]+=c*d
    return out
def schur(shape):
    out=Counter()
    for p in permutations(range(len(shape))):
        s=(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
        a={():Fraction(s)}
        for i,j in enumerate(p):a=times(a,h(shape[i]-i+j))
        out.update(a)
    return {cyc:c for cyc,c in out.items() if c}
