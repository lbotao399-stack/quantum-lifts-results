"""Direct rational tests of the line coefficients and of both Ward brackets.

Use the unrestricted jet algebra, including the constant ghost. The colour
calculation uses literal sl(3) matrices, with no representation quotient,
fitted parameters, probe-specific inverse or trace normal-ordering routine.
"""
import json
import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial
from pathlib import Path

from line import pair, coefficients

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNTIME = ROOT/'algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work'
FAN = ROOT/'algorithms/pure_jet_orders_20261205'
DATA = ROOT/'algorithms/su_full_jet_census_20261206/data'
sys.path[:0] = [str(FAN),str(RUNTIME/'so8-bmn/vendor'),str(RUNTIME/'so8-protected'),
                str(RUNTIME/'upstream')]
import fan_action
import fan_moments
import q1d_exact
import q2d_exact
import q2bmn
from fortuity.full.letters import Q_letter, is_ferm
from fortuity.full.q1 import pair_rule

V = (0,0,())
SHAPES = tuple(s for i in range(4) for s in combinations(range(3),i))


def check_packets():
    receipt = {}
    for name in ('reverse-ward-nine', 'ward-separation-degree12'):
        path = DATA/(name+'.json')
        packet = json.loads(path.read_bytes())
        expected = {(k,*((a,b,tuple(s)) for a,b,s in labels)):F(v)
                    for k,*labels,v in packet['coefficients']}
        assert len(expected)==len(packet['coefficients'])
        assert coefficients(packet['degree'])==expected
        receipt[name] = dict(Counter(k[0] for k in expected))
    return receipt


def jetwords(n,d):
    def go(k,left):
        if k == 1:
            for a in range(left+1):
                yield ((a,left-a),)
            return
        for a in range(left+1):
            for b in range(left+1-a):
                for t in go(k-1,left-a-b):
                    yield ((a,b),)+t
    yield from go(n,d)


def check_symbols():
    # Every exterior word. The jet factor separates from its exterior support.
    for s,t in product(SHAPES,repeat=2):
        a = sorted((x,p[2],q[2]) for x,p,q in pair_rule(s,t) if p[:2]==(1,0) and x)
        b = sorted((x,p,q) for x,p,q in fan_action.theta_rule((s,t)) if x)
        assert a==b
    for labels in product(SHAPES,repeat=3):
        assert sorted(q2bmn.triple_rule(*labels))==sorted(fan_action.theta_rule(labels))
    counts = Counter()
    for d in range(7):
        for x,y in jetwords(2,d):
            a = sorted((t,z[:2],w[:2]) for t,z,w in
                       q1d_exact.pair_terms(x+((0,1,2),),y+((),)))
            b = sorted(fan_moments.jet_terms((x,y)))
            sign, = [t for t,z,w in pair_rule((0,1,2),()) if z[:2]==(1,0)]
            assert a==sorted((sign*t,z,w) for t,z,w in b)
            counts['one_loop_jet_pairs']+=1
        for jets in jetwords(3,d):
            assert sorted(q2d_exact.jet_terms(jets))==sorted(fan_moments.jet_terms(jets))
            counts['two_loop_jet_triples']+=1
    return dict(counts,one_loop_flavours=64,two_loop_flavours=512)


def diag(i,j):
    return tuple(int(m==i==n)-int(m==j==n) for m,n in product(range(3),repeat=2))


def bracket(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j]-B[3*i+k]*A[3*k+j] for k in range(3))
                 for i,j in product(range(3),repeat=2))


def tr(A,B):
    return sum(A[i*3+j]*B[j*3+i] for i,j in product(range(3),repeat=2))


BASIS = [tuple(int(i==r and j==s) for r,s in product(range(3),repeat=2))
         for i,j in permutations(range(3),2)]+[diag(0,1),diag(1,2)]
# Integer numerators of the trace-dual matrices. All denominators are restored.
DUAL3 = [tuple(3*t for t in BASIS[i]) for i in (2,4,0,5,1,3)] + [
    (2,0,0,0,-1,0,0,0,-1),(1,0,0,0,1,0,0,0,-2)]
assert all(tr(D,E)==3*int(i==j) for i,D in enumerate(DUAL3) for j,E in enumerate(BASIS))


@cache
def colours(indices):
    out = []
    for i,X in enumerate(BASIS):
        A = X
        for k in indices:
            A = bracket(A,DUAL3[k])
        for j,Y in enumerate(BASIS):
            if w := tr(A,Y):
                out.append((i,j,F((-1)**(len(indices)-1)*w,3**len(indices))))
    return out


@cache
def join(i,j):
    A=bracket(DUAL3[i], DUAL3[j])
    return [(h,F(t,9)) for h,B in enumerate(BASIS) if (t:=tr(A,B))]


def sign(word,perm):
    odds = [i for i in perm if is_ferm(word[i][0])]
    return (-1)**sum(i>j for k,i in enumerate(odds) for j in odds[k+1:])


def add(out,word,x):
    if not x:
        return
    odds = [u for u in word if is_ferm(u[0])]
    if len(odds)!=len(set(odds)):
        return
    perm = sorted(range(len(word)),key=word.__getitem__)
    w = tuple(word[i] for i in perm)
    out[w]=out.get(w,0)+x*sign(word,perm)
    if not out[w]:
        del out[w]


def classical(l):
    # Include both splits with one empty part of the unrestricted series.
    if l == V:
        yield 1,V,V
    else:
        yield from Q_letter(l)
        yield 1,V,l
        yield (-1)**len(l[2]),l,V


@cache
def local(kind, n, word):
    out = {}
    if kind=='P':
        (a,b,s),i=word[0]
        if n==0:
            if a and 1 not in s:
                z=(a-1,b,tuple(sorted((*s,1))))
                add(out,((z,i),),(-1)**(2 in s))
        else:
            (c,d,t),j=word[1]
            value=pair(word[0][0],word[1][0])
            if value:
                u=tuple(f for f in range(3) if (f in s)+(f in t)-(f!=1))
                for k,colour in join(i,j):
                    add(out,(((a+c,b+d+1,u),k),),colour*value)
        return tuple(out.items())
    if n==0:
        l,k=word[0]
        for h,x,y in classical(l):
            for i,j in product(range(8),repeat=2):
                v=tr(DUAL3[k],bracket(BASIS[i],BASIS[j]))
                add(out,((x,i),(y,j)),F(h*v,6))
        return tuple(out.items())
    coeff=F((-1)**(n+1)*2**n,factorial(n)**3*(n+1))
    for perm in permutations(range(n+1)):
        if perm[0]>perm[-1]:
            continue
        letters=tuple(word[i][0] for i in perm)
        ext=tuple(l[2] for l in letters)
        jets=tuple(l[:2] for l in letters)
        rule=q2bmn.triple_rule(*ext) if n==2 else fan_action.theta_rule(ext)
        for w,s,t in rule:
            if not w:continue
            jet=q2d_exact.jet_terms(jets) if n==2 else fan_moments.jet_terms(jets)
            for u,x,y in jet:
                for i,j,m in colours(tuple(word[i][1] for i in perm)):
                    add(out,((x+(s,),i),(y+(t,),j)),coeff*w*u*m*sign(word,perm))
    return tuple(out.items())


def apply(kind,n,poly):
    out={}
    for word,v in poly.items():
        for chosen in combinations(range(len(word)),n+1):
            rest=tuple(i for i in range(len(word)) if i not in chosen)
            front=tuple(word[i] for i in chosen)
            tail=tuple(word[i] for i in rest)
            scale=v*sign(word,chosen+rest)
            for new,x in local(kind,n,front):
                add(out,new+tail,scale*x)
    return out


def check(word,n):
    w={}
    add(w,word,F(1))
    assert w
    steps=[]
    for k in (0,1):
        p,q=('P',k),('Q',n-k)
        for a,b in ((p,q),(q,p)):
            steps.append(apply(*b,apply(*a,w)))
    assert not {v:x for v in set().union(*steps) if (x:=sum(d.get(v,0) for d in steps))}
    return tuple(map(len,steps))


def tests(n):
    # Cover all flavour assignments at low orders. Include constant ghosts.
    if n<=2:
        for ss in combinations_with_replacement(SHAPES,n+1):
            if any(sum(i in s for s in ss)<n-(i==1) for i in range(3)):
                continue
            for dot in (0,1):
                for inds in ([(2,0),(2,4)] if n==1 else [(2,4,0),(2,0,3)]):
                    yield tuple(((int(i==0)*dot,int(i==n)*dot,s),j)
                                for i,(s,j) in enumerate(zip(ss,inds)))
    else:
        for r in range(3):
            for dot in (0,1):
                yield tuple(((int(i==1)*dot,0,tuple(k for k in (0,1,2) if i!=(k+r)%(n+1))),j)
                            for i,j in enumerate((2,4,0,3,5,1)[:n+1]))


def run(orders):
    out={}
    for n in orders:
        counts=[0]*4
        cases=0
        for w in tests(n):
            numbers=check(w,n)
            counts=[a+b for a,b in zip(counts,numbers)]
            cases+=1
        out[n]={'inputs':cases,'coordinates_before_cancellation':counts}
        local.cache_clear()
    return out


if __name__=='__main__':
    print(json.dumps(run([int(x) for x in sys.argv[1:]] or [1,2,3]),indent=2))
