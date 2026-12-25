"""Independent native test of all four commutator rules before scalar sorting."""
from collections import Counter
from itertools import product
from functools import cache

from audit import PHI, PLUS, MINUS, Q1d_multi

G = (PLUS,MINUS)
K = G
TYPES = ((),(PLUS,),(MINUS,),G)


@cache
def orient(w,marks):
    if not w:
        return (19,None) if not marks else ((1,(marks,())) if len(marks)==2 else (0,None))
    n = len(w)
    x,y = (min(u[i:]+u[:i] for i in range(n)) for u in (w,w[::-1]))
    sign = (-1)**(n+len(marks))
    if x==y and sign<0:
        return 0,None
    return (1 if x<=y else sign),(marks,min(x,y))


def normalize(pairs):
    val,keys = 1,[]
    for w,m in pairs:
        if len(set(m))!=len(m):
            return 0,()
        if m==G[::-1]:
            m = G
            val = -val
        sign,t = orient(w,m)
        if not sign:
            return 0,()
        val *= sign
        if t is None:
            continue
        if len(m)==1:
            if t in keys:
                return 0,()
            val *= (-1)**sum(len(k[0])==1 and k>t for k in keys)
        keys.append(t)
    return val,tuple(sorted(keys))


def native(word):
    out = Counter()
    for traces,mult in Q1d_multi(word,19,'SO_odd').items():
        pairs = [(tuple(t[2][0] for t in tr if t[2]),tuple(t for t in tr if not t[2])) for tr in traces]
        sign,key = normalize(pairs)
        out[key] -= sign*mult
    return {k:v for k,v in out.items() if v}


def cuts(w,marks):
    out = Counter()
    def add(c,*pairs):
        val,key = normalize(pairs)
        out[key] += -2*c*val
    for i,k in enumerate(w):
        if k!=2:
            continue
        a,b = w[:i],w[i+1:]
        add(1,(a,K),(b,marks))
        if marks==K:
            continue
        add(1,(a,marks),(b,K))
        if not marks:
            add(-1,(a,(PLUS,)),(b,(MINUS,)))
            add(1,(a,(MINUS,)),(b,(PLUS,)))
            add(-4*(-1)**len(a),(a[::-1]+b,K))
    return {k:v for k,v in out.items() if v}


def check():
    count,nonzero,joins = 0,0,0
    first = (0,0,(0,1))
    for n in range(1,7):
        for w in product(range(3),repeat=n):
            if 2 not in w:
                continue
            tr = (first,)+tuple(PHI[i] for i in w)
            for m in TYPES:
                x,y = native((tr+m,)),cuts(w,m)
                assert x==y,(w,m,x,y)
                count += 1
                nonzero += int(bool(x))
    for a,b in product(TYPES,repeat=2):
        for w in product(range(2),repeat=3):
            u = (first,PHI[w[0]],PHI[w[1]])+a
            v = (PHI[2],PHI[w[2]],PHI[0])+b
            result = native((u,v))
            assert not result,(w,a,b,result)
            joins += 1
    return dict(internal=count,nonzero=nonzero,joins=joins)


if __name__=='__main__':
    print(check())
