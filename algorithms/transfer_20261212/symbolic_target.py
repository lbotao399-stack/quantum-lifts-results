"""Necessary conditions for the top trace coefficients of a Cartan-invisible second target."""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter
from functools import cache
from flint import fmpz_mat

# X,U,V, P(X),M(X),P(U),M(U)=P(V),M(V)
jets=((1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2))
odd={1,2,5,6,7}
acts=(((3,1),(5,2),(6,1)),((4,1),(6,1),(7,2)),(None,(3,1),(4,1)))
def sign(terms):
    a=tuple(terms)
    if len(a)!=len(set(a)):return 0
    return (-1)**sum(u>v for k,u in enumerate(a) for v in a[k+1:])
def canonical(r):
    q=[]
    for t in r:
        if sum(v in odd for v in t)%2:q.append(tuple(sorted(t)))
    a=sign(q)
    b=tuple(sorted(tuple(sorted(t)) for t in r))
    for t in r:a*=sign(i for i in t if i in odd)
    return a,b
def charge(r):
    return tuple(sum(jets[i][a] for t in r for i in t) for a in range(3))
def derivative(r,d,marked=-1):
    ans=Counter()
    s=1
    for i,t in enumerate(r):
        for j,x in enumerate(t):
            if (marked<0 or i==marked) and acts[d][x]:
                z,times=acts[d][x]
                a,b=canonical(r[:i]+(t[:j]+(z,)+t[j+1:],)+r[i+1:])
                if a:ans[b]+=s*a*times
            if d==2 and x in odd:s=-s
    return {b:c for b,c in ans.items() if c}

@cache
def plain(n):
    if n==0:return ((),)
    return tuple((0,)*(n-i-j)+(1,)*i+(2,)*j for i,j in product(range(2),repeat=2) if i+j<=n)
@cache
def pairs(n):
    return tuple(r for r in combinations_with_replacement(plain(2),n) if canonical(r)[0])
def tops(r):
    ans=set();want=(2*r-3,3,3)
    for t in pairs(r):
        for i,j in product(range(3),range(3,8)):
            a,b=canonical(((i,j),)+t)
            if a and charge(b)==want:ans.add(b)
    return sorted(ans)
def translations(r):
    want=(2*r-3,3,3)
    for t in pairs(r+1):
        for d,u in enumerate((1,2,0)):
            if tuple(x+(j==u) for j,x in enumerate(charge(t)))==want:
                yield derivative(t,d)
def rankof(m,check):
    if not check:return fmpz_mat(m).rank() if m else 0
    from math import gcd
    piv={}
    for col in zip(*m):
        a=list(col)
        for i in range(len(a)):
            if not a[i]:continue
            if i not in piv:piv[i]=a;break
            b=piv[i]
            d=gcd(a[i],b[i])
            a=[v*(b[i]//d)-w*(a[i]//d) for v,w in zip(a,b)]
    return len(piv)

def constraint(rows,check):
    # Direct sum over all spectator multisets. A single marked trace is a derivative.
    families=set()
    for row in rows:
        for a in row:
            j,= [i for i,t in enumerate(a) if max(t)>2]
            families.add((a[:j]+a[j+1:],charge((a[j],)),len(a[j])))
    images=[]
    for spectator,wt,k in sorted(families):
        for t in plain(k):
            for d,u in enumerate((1,2,0)):
                if tuple(x+(j==u) for j,x in enumerate(charge((t,))))==wt:
                    v=derivative((t,)+spectator,d,0)
                    if v:images.append(v)
    keys=sorted({a for row in rows+images for a in row})
    matrix=[[row.get(x,0) for x in keys] for row in rows+images]
    return rankof(matrix,check)-rankof(matrix[len(rows):],check)
def merge(a):
    row=Counter()
    for i,j in combinations(range(len(a)),2):
        z=tuple(t for k,t in enumerate(a) if k!=i and k!=j)
        # Move i,j to the front, preserving the other blocks.
        p=tuple(t for t in (i,j,*[k for k in range(len(a)) if k not in (i,j)]) if sum(v in odd for v in a[t])%2)
        s,b=canonical((a[i]+a[j],)+z)
        if s:row[b]+=sign(p)*s
    return dict(row)
def analyze(r,check=False):
    t=tops(r)
    cols=list(translations(r))
    rank=rankof([[row.get(x,0) for x in t] for row in cols],check)
    u=[{x:1,**merge(x)} for x in t]
    return [len(t),len(cols),rank,constraint([{x:1} for x in t],check),constraint(u,check)]
if __name__=='__main__':
    for r in (3,4):assert analyze(r)==analyze(r,True)==[12,4,4,4,8]
