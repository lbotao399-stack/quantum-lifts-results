"""Reconstruct an exact chain with a non-closed direct Q2 term.

Only the displayed cyclic trace identities are used in solving. Any additional
finite-colour identities give another quotient of the same solution.
"""
import json
import sys
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from pathlib import Path

from check_ward import q1d_exact, q2d_exact
from fortuity.full.words import canon_multi, canon_word, Q_expr
from fortuity.full.wordenum import necklaces_with_content
from fortuity.full.letters import is_ferm
from line import exterior

HERE = Path(__file__).resolve().parent
FLAVOURS = (0,1,2)


def accumulate(a,b,c):
    for i,x in b.items():
        t = a.get(i,0)+x*c
        if t:
            a[i] = t
        else:
            a.pop(i,None)


def total(*rows):
    result = {}
    for c,row in rows:
        accumulate(result,row,c)
    return result


def times(a,b):
    out = {}
    for x,c in a.items():
        for y,d in b.items():
            s,m = canon_multi(x+y)
            if s:
                accumulate(out,{m:c*d},s)
    return out


def q(n,a,colours):
    if not n:
        return dict(Q_expr(a))
    rule = {1:q1d_exact.Q1d_multi, 2:q2d_exact.Q2d_multi}[n]
    return total(*((v,rule(w,colours)) for w,v in a.items()))


def factors():
    result = []
    for i in FLAVOURS:
        j = (i+1)%3
        # The third factor is phi3 times theta_1 theta_3 in one-based notation.
        s,w = canon_word(((0,0,(i,)),(0,0,tuple(sorted((i,j))))))
        assert s and not Q_expr({(w,):s})
        result.append({(w,):s})
    return result


def weight(w):
    letters = [l for trace in w for l in trace]
    return (sum(l[0] for l in letters),sum(l[1] for l in letters),
            *(sum(f in l[2] for l in letters) for f in FLAVOURS))


@cache
def content(x,y,first=(0,0,())):
    if not y:
        return ((),) if not any(x) else ()
    out = []
    for v in product(*(range(k+1) for k in x)):
        if max(v[2:])>1 or not 0<sum(v)<=sum(x)-y+1:
            continue
        l = v[:2]+(tuple(f for f in FLAVOURS if v[2+f]),)
        if l>=first:
            rest = tuple(i-j for i,j in zip(x,v))
            out.extend((l,)+c for c in content(rest,y-1,l))
    return tuple(out)


def single_traces(x,y):
    for c in content(x,y):
        if max(map(c.count,c))==1:
            for z in permutations(c[1:]):
                yield ((c[0],)+z,)
        else:
            for trace in necklaces_with_content(c):
                yield (trace,)


def repair(image,y):
    """Solve only for a particular primitive. Its equality is checked directly."""
    x, = {weight(w) for w in image}
    words = sorted(single_traces(x,y),key=lambda w:len(Q_expr({w:1})))
    basis,primitive,rhs = {},{},dict(image)
    for word in words:
        values = Q_expr({word:1})
        lifts = {word:Fraction(1)}
        while values:
            i = max(values)
            if i not in basis:
                c = Fraction(1,values[i])
                basis[i] = total((c,values)),total((c,lifts))
                break
            u,v = basis[i]
            c = -values[i]
            accumulate(values,u,c)
            accumulate(lifts,v,c)
        while rhs and (i:=max(rhs)) in basis:
            u,v = basis[i]
            c = -rhs[i]
            accumulate(rhs,u,c)
            accumulate(primitive,v,c)
        if not rhs:
            break
    assert not total((1,image),(1,Q_expr(primitive)))
    return primitive


def construct():
    a = factors()
    source = times(times(a[0],a[1]),a[2])
    # Cyclic permutations of the three odd factors are even.
    first = {}
    for i in FLAVOURS:
        pair = times(a[i],a[(i+1)%3])
        local = repair(q(1,pair,3),3)
        accumulate(first,times(local,a[(i+2)%3]),1)
    second = repair(total((1,q(2,source,3)),(1,q(1,first,3))),4)
    third = repair(q(1,second,3),3)
    return source,first,second,third


def coordinate(poly,slots):
    """Literal matrix-unit substitution. Odd generators are ordered as in slots."""
    letters = tuple(x for x,_,_ in slots)
    value = 0
    for (trace,),c in poly.items():
        if sorted(trace)!=sorted(letters):
            continue
        for order in permutations(range(len(trace))):
            if any(trace[j]!=letters[i] for j,i in enumerate(order)):
                continue
            if all(slots[i][2]==slots[j][1] for i,j in zip(order,order[1:]+order[:1])):
                value += c*exterior([i for i in order if is_ferm(letters[i])])
    return value


def coefficients(direct):
    x,y,z = [(0,0,(i,)) for i in FLAVOURS]
    a,b,c = (0,2,()),(2,0,()),(0,1,())
    return (
        coordinate(direct,[(x,1,2),(y,2,3),(z,1,2),(a,2,1),(b,3,1)]),
        coordinate(Q_expr(direct),[(x,1,2),(y,1,3),(z,2,1),(c,2,1),(c,1,2),(b,3,1)]))


def verify(chain,N):
    o,u,v,w = chain
    w = total((Fraction(N,3),w))
    terms = [[q(0,o,N)], [q(1,o,N),q(0,u,N)],
             [q(2,o,N),q(1,u,N),q(0,v,N)], [q(2,u,N),q(1,v,N),q(0,w,N)]]
    for k,row in enumerate(terms):
        assert not total(*((1,t) for t in row))
        assert all(weight(m)==(k,k,3-k,3-k,3-k) and sum(map(len,m))==7-k
                   for t in row for m in t)
    direct = terms[2][0]
    assert not total((1,Q_expr(direct)),(1,q(1,terms[1][0],N)))
    assert coefficients(direct)==(-4,Fraction(-14,3))
    # Native input bound for the omitted Q3 on O0.
    for word in o:
        assert sum(sorted(len(l[2]) for tr in word for l in tr)[-4:]) < 9
    assert max(sum(sorted(len(l[2]) for tr in m for l in tr)[-3:]) for m in u)==5
    return [[len(t) for t in row] for row in terms]


def encode(poly):
    return [[str(c),m] for m,c in sorted(poly.items())]


def decode(data):
    return {tuple(tuple((a,b,tuple(s)) for a,b,s in t) for t in m):Fraction(c)
            for c,m in data}


def run():
    chain = construct()
    checks = [verify(chain,N) for N in (3,4,5)]
    assert checks[0]==checks[1]==checks[2]
    return dict(chain_at_three=[encode(p) for p in chain],
                direct=encode(q(2,chain[0],3)),via_first=encode(q(1,chain[1],3)),
                support=checks[0],matrix_unit_coefficients=list(map(str,coefficients(q(2,chain[0],3)))))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    output = json.dumps(run(),sort_keys=True,separators=(',',':'))+'\n'
    if sys.argv[1:]==['--write']:
        (HERE/'chain.json').write_text(output)
    else:
        assert (HERE/'chain.json').read_text()==output
    print('Exact chain verified at N=3,4,5')
