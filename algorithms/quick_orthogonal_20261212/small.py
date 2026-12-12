"""Sparse rational row and coordinate operations. No archived pivots."""
from fractions import Fraction as F
from math import gcd,lcm
from collections import defaultdict
from itertools import product

def sub(row,base,c):
    for j,x in base.items():
        v=row.get(j,0)-x*c
        if v:row[j]=v
        else:row.pop(j,None)

def echelon(rows):
    output={}
    for r in rows:
        a={j:F(x) for j,x in r.items() if x}
        while a:
            i=min(a);c=a[i]
            if i in output:sub(a,output[i],c)
            else:
                output[i]={j:v/c for j,v in a.items()}
                break
    return output

def kernel():
    from terminal_commutators import words
    from so11_algebra import commuting_norm
    basis=words((4,4,2,2,2))
    eq=defaultdict(dict)
    for j,m in enumerate(basis):
        for a,b in [(1,0),(3,2),(4,3)]:
            for k,t in enumerate(m):
                if not t[a] or (b<2 and t[b]):continue
                y=list(t);y[a]-=1;y[b]+=1
                s,v=commuting_norm(m[:k]+(tuple(y),)+m[k+1:])
                if s:
                    row=eq[a,v];row[j]=row.get(j,0)+s*t[a]
    # Larger, costlier query blocks are pivoted first.
    from math import prod, factorial
    def cost(j):
        m=basis[j]
        return (prod(max(1,factorial(sum(t)-1)//(2*prod(factorial(x) for x in t))) for t in m),max(map(sum,m)),-len(m),j)
    order=sorted(range(len(basis)),key=cost,reverse=True)
    pos={j:i for i,j in enumerate(order)}
    qu=echelon({pos[j]:x for j,x in r.items()} for r in eq.values())
    piv={order[i]:{order[j]:x for j,x in r.items()} for i,r in qu.items()}
    free=[i for i in range(len(basis)) if i not in piv]
    rows={i:{k:F(1)} for k,i in enumerate(free)}
    for i in sorted(piv,key=pos.get,reverse=True):
        vec={}
        for j,x in piv[i].items():
            if j!=i:sub(vec,rows[j],x)
        rows[i]=vec
    for col in eq.values():
        res={}
        for j,x in col.items():sub(res,rows[j],x)
        assert not res
    return basis,free,[rows[i] for i in range(len(basis))],len(eq)

def solve(rows,values,target):
    A=echelon({i:x for i,x in enumerate(row) if x} for row in rows)
    cols=sorted(A)
    B=echelon({i:r[j] for i,r in enumerate(rows) if r[j]} for j in cols)
    chosen=sorted(B)
    n=len(cols)
    assert n==len(chosen) and n>0
    def invert(mat,b):
        v=echelon(dict(enumerate([*row,y])) for row,y in zip(mat,b))
        x=[F(0)]*n
        for i in reversed(range(n)):
            x[i]=v[i].get(n,0)-sum(v[i].get(j,0)*x[j] for j in range(i+1,n))
        return x
    square=[[rows[i][j] for j in cols] for i in chosen]
    weights=invert(zip(*square),[target[j] for j in cols])
    functional=invert(square,[values[i] for i in chosen])
    assert all(sum(rows[i][j]*v for i,v in zip(chosen,weights))==u for j,u in enumerate(target))
    assert all(sum(r[j]*c for j,c in zip(cols,functional))==s for r,s in zip(rows,values))
    return chosen,weights,cols,functional,sum(values[i]*x for i,x in zip(chosen,weights))
