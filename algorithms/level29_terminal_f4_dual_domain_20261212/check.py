"""Exact terminal SU3 bracket and F4 partial dual-domain bound.
Python 3 + SymPy. No symmetry projection or cochain selection.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from sympy import Matrix, zeros

def su3():
    basis=[]
    for i,j in product(range(3),repeat=2):
        if i!=j:
            m=zeros(3);m[i,j]=1;basis.append(m)
    for i in (0,1):
        m=zeros(3);m[i,i]=1;m[2,2]=-1;basis.append(m)
    def coords(m):
        return [m[i,j] for i,j in product(range(3),repeat=2) if i!=j]+[m[0,0],m[1,1]]
    B=zeros(64,56)
    for col,(i,j,k) in enumerate(combinations(range(8),3)):
        for a,b,c,s in ((i,j,k,1),(i,k,j,-1),(j,k,i,1)):
            for t,v in enumerate(coords(basis[a]*basis[b]-basis[b]*basis[a])):
                B[8*t+c,col]+=s*v
    G=B.T*B
    d=G.det()
    assert d==204929208725502799872 and B.rank()==56
    metric=Matrix([[(a*b).trace() for b in basis] for a in basis])
    assert metric.det()==-3
    print("SU3 bracket rank, Gram determinant, two residues, trace metric determinant:",
          B.rank(),d,d%1000003,d%1000033,metric.det())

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
@cache
def orbit(w):
    o={w:1};todo=[w]
    while todo:
        v=todo.pop()
        for i in range(4):
            x=refl(v,i)
            if x not in o:o[x]=-o[v];todo.append(x)
    return o
def f4():
    w=(0,0,2,1)
    p=schur((3,3,3))
    total=sum(c*decomp(w,cyc).get(w,0) for cyc,c in p.items())
    assert len(p)==12 and total==607464
    M=Matrix(C).T;Mi=M.inv()
    def rootcoord(w):
        v=Mi*Matrix(w)
        assert all(x.q==1 for x in v)
        return tuple(map(int,v))
    def dynkin(v):return tuple(map(int,M*Matrix(v)))
    positive=sorted(rootcoord(r) for r in R if min(rootcoord(r))>=0)
    assert len(positive)==24
    maxr=rootcoord(w)
    box=list(product(*(range(i+1) for i in maxr)))
    parts=Counter({(0,0,0,0):1})
    for alpha in positive:
        for b in box:
            d=tuple(i-j for i,j in zip(b,alpha))
            if min(d)>=0:parts[b]+=parts[d]
    orbitnum=orbit(tuple(i+1 for i in w))
    assert len(orbitnum)==1152
    terms=[(rootcoord(tuple(i-1 for i in v)),s) for v,s in orbitnum.items()]
    weights={};dominant=0
    for b in box:
        mu=dynkin(b)
        if min(mu)<0:continue
        m=sum(s*parts[tuple(i-j for i,j in zip(v,b))] for v,s in terms)
        assert m>=0
        if m:
            dominant+=1
            for v in orbit(mu):
                assert v not in weights
                weights[v]=m
    assert maxr==(5,10,15,8) and len(weights)==3505 and dominant==23
    G=Matrix([[C[i][j]*[2,2,1,1][j] for j in range(4)] for i in range(4)])
    assert G==G.T
    wd=Fraction(1)
    for a in positive:
        v=Matrix(a);norm=(v.T*G*v)[0]
        cor=[Fraction(int(a[i]*G[i,i]),int(norm)) for i in range(4)]
        wd*=sum((w[i]+1)*cor[i] for i in range(4))/sum(cor)
    assert wd==sum(weights.values())==205751
    adams=Counter()
    for v,m in weights.items():
        s,t=chamber(tuple(2*i+1 for i in v));adams[t]+=s*m
    scalar=Counter()
    for cyc,c in p.items():
        for v,m in decomp((0,0,0,0),cyc).items():scalar[v]+=c*m
    assert all(x>=0 and x.denominator==1 for x in scalar.values())
    trace=sum(scalar[v]*m for v,m in adams.items())
    paired=Counter()
    for v,m in weights.items():
        s,u=chamber(tuple(i+j+1 for i,j in zip(w,v)));paired[u]+=s*m
    assert all(x>=0 for x in paired.values())
    independent=sum(scalar[v]*m for v,m in paired.items())
    assert independent==total
    bound=(total+trace)/2
    assert trace==4904 and bound==306184
    print("F4 A4 dimension, ordered invariant pairing, independent pairing, exchange trace, bound, rank lower bound:",
          wd,total,independent,trace,bound,658486-bound)
if __name__=="__main__":
    assert __debug__
    su3()
    f4()
