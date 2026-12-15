"""Continuation of PR18: exact scalar bracket ranks, triangular native boundary bound."""
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,permutations,product
from functools import cache
from math import gcd

E=[(i,j) for i in range(3) for j in range(3) if i!=j]
B=[{(i,j):1} for i,j in E]+[{(i,i):1,(2,2):-1} for i in (0,1)]
W=[tuple(int(k==i)-int(k==j) for k in range(3)) for i,j in E]+[(0,0,0)]*2
Z=(0,0,0)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mm(a,b):
    c=Counter()
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            if j==k:c[i,l]+=v*w
    return c
F=[[] for i in range(8)]
for i,j in product(range(8),repeat=2):
    c=mm(B[i],B[j]);c.subtract(mm(B[j],B[i]))
    assert sum(c[k,k] for k in range(3))==0
    for k,v in enumerate([c[e] for e in E]+[c[0,0],c[1,1]]):
        if v:
            assert add(W[i],W[j])==W[k]
            F[k].append((i,j,v))
@cache
def mon(n):return tuple(combinations_with_replacement(range(8),n))
@cache
def wt(m):return tuple(sum(W[i][j] for i in m) for j in range(3))
@cache
def insert(m,i):return tuple(sorted(m+(i,)))
def rank_sparse(cols,p):
    basis={}
    for col in cols:
        a=dict(col)
        while a:
            t=min(a);v=a[t]
            if t not in basis:
                if p:
                    inv=pow(v,-1,p);a={k:(w*inv)%p for k,w in a.items()}
                else:
                    g=0
                    for w in a.values():g=gcd(g,w)
                    if v<0:g=-g
                    a={k:w//g for k,w in a.items()}
                basis[t]=a;break
            b=basis[t]
            if p:
                for k,w in b.items():
                    n=(a.get(k,0)-v*w)%p
                    if n:a[k]=n
                    elif k in a:del a[k]
            else:
                scale=b[t];g=gcd(scale,v);scale//=g;v//=g
                if scale!=1:a={k:w*scale for k,w in a.items()}
                for k,w in b.items():
                    n=a.get(k,0)-v*w
                    if n:a[k]=n
                    elif k in a:del a[k]
                g=0
                for w in a.values():g=gcd(g,w)
                if g>1:a={k:w//g for k,w in a.items()}
    return len(basis)
def quotient(a,b):
    counts=Counter(add(wt(x),wt(y)) for x,y in product(mon(a),mon(b)))
    cols=defaultdict(list)
    for x,y,k in product(mon(a-1),mon(b-1),range(8)):
        w=add(add(wt(x),wt(y)),W[k])
        cols[w].append({(insert(x,i),insert(y,j)):v for i,j,v in F[k]})
    ranks={}
    for w,c in sorted(cols.items()):
        r=rank_sparse(c,0)
        assert r==rank_sparse(c,1000003)==rank_sparse(c,1000033)
        ranks[w]=r
    assert all(counts[w]>=r for w,r in ranks.items())
    counts.subtract(ranks)
    print((a,b),sum(ranks.values()),sum(counts.values()),len(ranks))
    assert (sum(ranks.values()),sum(counts.values()),len(ranks))=={(5,2):(16630,11882,127),(4,2):(6291,5589,91),(5,1):(2484,3852,91)}[a,b]
    return +counts

def mult(a,b):
    c=Counter()
    for w,m in a.items():
        for v,n in b.items():c[add(w,v)]+=m*n
    return c
@cache
def ch(n,odd):
    return Counter(wt(s) for s in (combinations if odd else combinations_with_replacement)(range(8),n))
def prod(*f):
    out=Counter({Z:1})
    for a in f:out=mult(out,a)
    return out
rho=(1,0,-1)
D=Counter({Z:1})
for i,j in ((0,1),(0,2),(1,2)):
    root=tuple(int(k==j)-int(k==i) for k in range(3))
    D=mult(D,Counter({Z:1,root:-1}))
def ck(a):
    x=sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*a[tuple(rho[i]-rho[p[i]] for i in range(3))] for p in permutations(range(3)))
    assert x==mult(a,D)[Z] and x>=0
    return x

if __name__=='__main__':
    rows={'++':(1,2,5,2),'+-':(2,1,5,2),'--':(3,0,5,2),'+1':(2,2,4,2),'-1':(3,1,4,2),'+2':(2,2,5,1),'-2':(3,1,5,1),'12':(3,2,4,1)}
    ideal={2:ch(1,True),3:ch(3,True)}
    S={ab:quotient(*ab) for ab in [(5,2),(4,2),(5,1)]}
    full=lower=0
    for name,(u,v,a,b) in rows.items():
        spectator=prod(ch(1,True),ch(v,True),ch(a,False),ch(b,False))
        dim=ck(mult(ch(u,True),spectator))
        rank=ck(spectator) if name=='++' else dim-ck(prod(ch(u,True)-ideal[u],ch(v,True)-ideal[v] if v>=2 else ch(v,True),ch(1,True),S.get((a,b),prod(ch(a,False),ch(b,False)))))
        print(name,dim,rank,dim-rank)
        full+=dim;lower+=rank
    assert (full,lower,full-lower-1665)==(16141,13476,1000)
    print('Full dimension, rank lower bound, classical H upper bound:',full,lower,full-lower-1665)
