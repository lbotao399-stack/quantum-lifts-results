"""Read back the rational packet without using its solver.

Check the direct kernel as nested brackets and by the ordered fan. Check
the classical split independently on each word in the correction chain.
"""
import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = ROOT/'algorithms/su3_independent_prime_20261118/runtime/work'
RUN = WORK/'cluster-next-v2.nosync/work'
sys.path[:0] = [str(ROOT/'algorithms/pure_jet_orders_20261205'),str(WORK/'sp3-native.nosync'),
                str(RUN/'so8-protected'),str(RUN/'so8-bmn/src'),str(RUN/'so8-bmn/vendor'),
                str(RUN/'upstream')]
from fan_action import act


def odd(l):
    return (len(l[2])+1)%2


def parity(w):
    return sum(map(odd,w))%2


def canonical(m):
    traces = []
    s = 1
    for tr in m:
        assert len(tr)>1
        rotations = {}
        for i in range(len(tr)):
            x = tr[i:]+tr[:i]
            v = (-1)**(parity(tr[:i])*parity(tr[i:]))
            if x in rotations and rotations[x]!=v:
                return 0,None
            rotations[x] = v
        t = min(rotations)
        s *= rotations[t]
        if parity(t):
            if t in traces:
                return 0,None
            s *= (-1)**sum(parity(z) for z in traces if z>t)
        traces.append(t)
    return s,tuple(sorted(traces))


def clean(rows):
    out = defaultdict(F)
    for w,c in rows:
        s,u = canonical(w)
        if s:
            out[u] += s*c
    return {m:c for m,c in out.items() if c}


def read(data):
    out = {tuple(tuple((a,b,tuple(s)) for a,b,s in tr) for tr in w):F(c) for c,w in data}
    assert len(out)==len(data) and clean(out.items())==out
    return out


def splits(l):
    a,b,s = l
    for i,j in product(range(a+1),range(b+1)):
        for mask in range(1<<len(s)):
            t = tuple(f for k,f in enumerate(s) if mask>>k&1)
            u = tuple(f for f in s if f not in t)
            if (not t and not i+j) or (not u and i+j==a+b):
                continue
            inversions = sum(p>q for p in t for q in u)
            yield (-1)**(len(s)+(1+len(t))*len(u)+inversions),(i,j,t),(a-i,b-j,u)


def split(poly):
    def terms():
        for w,c in poly.items():
            sign = 1
            for j,tr in enumerate(w):
                for i,l in enumerate(tr):
                    for factor,x,y in splits(l):
                        yield w[:j]+(tr[:i]+(x,y)+tr[i+1:],)+w[j+1:],sign*factor*c
                    if odd(l):
                        sign = -sign
    return clean(terms())


def bracket(poly,x):
    return {v:c*sign for w,c in poly.items() for v,sign in ((w+(x,),1),((x,)+w,-1))}


def direct_formula():
    # Fully labelled path sum. The two identical pieces of the reversal
    # orbit contribute with half the unoriented weight.
    def terms():
        for p in permutations(range(3)):
            for i,c in ((0,4),(1,-2),(2,4)):
                expr = {((2-i,i,()),):F(c,12)}
                for k in p:
                    expr = bracket(expr,(0,0,(k,)))
                for w,v in expr.items():
                    yield (w+((i,2-i,()),),),v
    return clean(terms())


def value(poly,assignment):
    # Evaluate all fields together as sparse matrices over the exterior
    # algebra. A pair (i,j) denotes the unit with row i and column j.
    result = F(0)
    for (tr,),scalar in poly.items():
        terms = {(i,i,0):scalar for i in range(1,4)}
        for l in tr:
            if l not in assignment:
                terms = {}
                break
            nxt = defaultdict(F)
            for (i,j,u),c in terms.items():
                for k,m,b in assignment[l]:
                    if j==k and not u&b:
                        nxt[i,m,u|b] += c*(-1)**((u//(2*b)).bit_count() if b else 0)
            terms = nxt
        result += sum(c for (i,j,u),c in terms.items() if i==j and u)
    return result


def check():
    packet = json.loads((HERE/'chain.json').read_bytes())
    source,u,v,w = map(read,packet['chain_at_three'])
    direct,via = map(read,(packet['direct'],packet['via_first']))
    x,y,z = [(0,0,(k,)) for k in range(3)]
    pair = ((x,(0,0,(0,1))),(y,(0,0,(1,2))),(z,(0,0,(0,2))))
    assert clean([(pair,1)])==source and not split(source)
    assert direct==direct_formula()
    d = split(direct)
    assignment = {x:[(1,2,0)],y:[(2,3,0)],z:[(1,2,0)],
                  (0,2,()):[(2,1,1)],(2,0,()):[(3,1,2)]}
    assert value(direct,assignment)==-4
    assignment = {x:[(1,2,0)],y:[(1,3,0)],z:[(2,1,0)],
                  (0,1,()):[(2,1,1),(1,2,2)],(2,0,()):[(3,1,4)]}
    assert value(d,assignment)==F(-14,3)
    assert split(via)=={m:-c for m,c in d.items()}
    assert len(d)==96
    for N in (3,4,5):
        p = [source,u,v,{m:c*F(N,3) for m,c in w.items()}]
        for r in range(1,4):
            rows = list(split(p[r]).items())
            for k in range(1,r+1):
                part = act(p[r-k],k,N,both_paths=True)
                if r==2:
                    assert part==(via if k==1 else direct)
                rows.extend(part.items())
            assert not clean(rows)
    return dict(classical_direct=len(d),colours=[3,4,5],checked_terms=sum(map(len,[*p,direct,via])),
                lengths=[len(t) for t in p],direct=len(direct),via_first=len(via),
                coordinates=['-4','-14/3'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(json.dumps(check(),indent=2))
