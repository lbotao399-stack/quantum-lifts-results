"""Exact dimensions of the symplectic trace ideal with zero dots."""
from functools import cache
from itertools import permutations,combinations,combinations_with_replacement,product
from collections import Counter
from math import factorial,prod

@cache
def parts(n,m=100):
    if n==0:return ((),)
    return tuple((i,)+t for i in range(min(m,n),0,-1) for t in parts(n-i,i))

@cache
def chi(shape,cycle):
    if not cycle:return int(not shape)
    k,*tail=cycle
    ans=0
    for i,t in enumerate(shape):
        a=list(shape)
        a[i]-=k
        j=i
        while j+1<len(shape) and a[j]<a[j+1]-1:
            a[j],a[j+1]=a[j+1]-1,a[j]+1
            j+=1
        if a[j]<0 or (j+1<len(shape) and a[j]<a[j+1]):continue
        while a and a[-1]==0:a.pop()
        ans+=(-1)**(j-i)*chi(tuple(a),tuple(tail))
    return ans

@cache
def pair_shapes(n,r):
    return tuple(tuple(t for a in shape for t in (a,a))
                 for shape in parts(n) if r<len(shape)<=n//2)

@cache
def total(c,r):
    return sum(chi(a,c) for a in pair_shapes(sum(c)//2,r))

@cache
def double(c):
    if not c:return {():1}
    ans=Counter()
    k=c[0]
    for t,v in double(c[1:]).items():
        ans[tuple(sorted((k,k)+t,reverse=True))]+=v
        ans[tuple(sorted((2*k,)+t,reverse=True))]+=v
    return dict(ans)

@cache
def trace(c,r):
    t=sum(v*total(d,r) for d,v in double(c).items())
    assert t%(2**len(c))==0
    return t>>len(c)

@cache
def cyc(a):
    t=abs(a)
    return [(u,(-1 if a<0 else 1)**(t-len(u))*factorial(t)//prod(k**h*factorial(h) for k,h in Counter(u).items())) for u in parts(t)]

@cache
def counts(content):
    rest=Counter({():1})
    for a in content:
        new=Counter()
        for u,v in cyc(a):
            for t,w in rest.items():
                new[tuple(sorted(u+t,reverse=True))]+=v*w
        rest=new
    return rest

@cache
def mult(content,r):
    den=prod(factorial(abs(a)) for a in content)
    x=sum(v*trace(c,r) for c,v in counts(content).items() if v)
    assert x>=0 and x%den==0
    return x//den

def ideal(r,enter):
    shape=(2*r,3,3) if enter else (2*r-1,2,2,2)
    d=len(shape)
    # One double jet on the separating side. A triple or two double jets, possibly equal on the incoming side.
    letters=list(combinations(range(d),2))
    cases=[(a,) for a in letters]
    if enter:
        cases=[(a,) for a in combinations(range(d),3)]+list(combinations_with_replacement(letters,2))
    result=[]
    for p in permutations(range(d)):
        sign=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        t=0
        for b in cases:
            w=[shape[i]+p[i]-i for i in range(d)]
            for a in b:
                for j in a:w[j]-=1
            if min(w)<0:continue
            m=tuple(sorted([x for x in w if x]+[v*(-1)**(len(a)-1) for a,v in Counter(b).items()]))
            t+=mult(m,r)
        result.append(sign*t)
    return sum(result),result
if __name__=='__main__':
    import sys,time
    n=int(sys.argv[1])
    for e in (True,False):print(ideal(n,e),time.process_time(),chi.cache_info(),flush=True)

def terminal(r):
    z=[];shape=(2*r-1,2,2,2)
    for p in permutations(range(4)):
        sign=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        w=[shape[i]+p[i]-i for i in range(4)]
        if min(w)>=0:z.append(sign*mult(tuple(sorted(k for k in w if k)),r))
    return sum(z),z
