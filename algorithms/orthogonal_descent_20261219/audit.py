"""Literal native checks on swaps, twisted reconnections and mixed paths.

Read the packet, without calling its moment recurrence. Each bubble-sort step
in the reconstruction uses the repository's original SO Q1d_multi on a trace
containing an actual second jet. Never use a finite field.
"""
from fractions import Fraction as F
from functools import cache
from itertools import product, combinations
from math import factorial
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'structural_reduction_20261204'))
from bootstrap import native
native()
from orthogonal_glueball_first_pair import PHI, PLUS, MINUS, ENTRIES, highest_product
from rank_four_lowered_replay import Q1d_multi


def multiset(a,b,c):
    slots = tuple(range(a+b+c))
    for first in combinations(slots,a):
        for second in combinations([i for i in slots if i not in first],b):
            yield tuple(0 if i in first else 1 if i in second else 2 for i in slots)


def times(x,y):
    # Polynomial in the 00 bilinear through its linear coefficient.
    return x[0]*y[0],x[0]*y[1]+x[1]*y[0]


class Native:
    def __init__(self):
        self.values = {(): (19,0), (0,0):(0,1)}
        self.mixed = {():(1,0)}
        self.calls = 0
        self.change = cache(self._change)

    def evaluate(self,tr):
        g = tuple(l for l in tr if not l[2])
        w = tuple(l[2][0] for l in tr if l[2])
        if not g:
            return self.values.get(w,(0,0))
        if g==(PLUS,MINUS):
            return self.mixed.get(w,(0,0))
        if g==(MINUS,PLUS):
            a,b = self.mixed.get(w,(0,0))
            return -a,-b
        return (0,0)

    def _change(self,w,mixed):
        i,j = w[:2]
        if i==j:
            return 0,0
        sign = 1 if i<j else -1
        jet = (0,0,tuple(sorted((i,j))))
        tr = (jet,)+tuple(PHI[l] for l in w[2:])
        if mixed:
            tr += (PLUS,MINUS)
        raw = Q1d_multi((tr,),19,'SO_odd')
        self.calls += 1
        x,y = 0,0
        for multi,c in raw.items():
            t = (1,0)
            for row in multi:
                t = times(t,self.evaluate(row))
            x -= sign*c*t[0]
            y -= sign*c*t[1]
        return x,y

    def lift(self,n,mixed,degree):
        vals = {}
        for w in multiset(n+2*degree,n,n):
            v = list(w)
            x = 0
            for j in range(1,len(w)):
                i = j
                while i and v[i]<v[i-1]:
                    x += self.change(tuple(v[i-1:]+v[:i-1]),mixed)[degree]
                    v[i-1],v[i] = v[i],v[i-1]
                    i -= 1
            vals[w] = x
        mean = F(sum(vals.values()),len(vals))
        table = self.mixed if mixed else self.values
        for w,x in vals.items():
            table[w] = (0,x-mean) if degree else (x-mean,0)
        for w in vals:
            z = (w[1],w[0])+w[2:]
            assert table[w][degree]-table[z][degree]==self.change(w,mixed)[degree]
            assert table[w]==table[w[1:]+w[:1]]
            assert table[w][degree]==(-1)**len(w)*table[w[::-1]][degree]
        return len(vals)

    def full(self):
        count = 0
        for n in range(1,4):
            count += self.lift(n,True,0)
            count += self.lift(n,False,0)
            count += self.lift(n,False,1)
        return count


@cache
def aux(w):
    state = {(0,0):1,(1,1):1}
    for x in w:
        state = {(a,d):v*c for (a,b),v in state.items() for i,d,c in ENTRIES[x] if i==b}
    return sum(v for (a,b),v in state.items() if a==b)


def logs(native):
    tab = [[F(0) for j in range(4)] for i in range(4)]
    for w,(x,y) in native.values.items():
        if not w:
            continue
        n = len(w)
        f = F((-1)**(n+1)*aux(w),2*n)
        tab[n//3][0] += f*x
        tab[n//3][1] += f*y
    for w,(x,_) in native.mixed.items():
        for j in range(len(w)+1):
            tab[len(w)//3][2] += F((-1)**len(w)*aux((0,)+w[:j]+(0,)+w[j:]),2)*x
        tab[len(w)//3][3] += (-1)**len(w)*aux(w)*x
    return tab


def extract(table,m,k):
    # Direct expansion in nine groups of labelled factors at the two
    # requested orders. Sum all ordered compositions rather than iterating
    # a series recurrence.
    ans = 0
    for n in range(k+1):
        factors = (0,)*n+(1,)*3+(2,)*3+(3,)*m
        def terms(seq,left):
            if not seq:
                return int(not left)
            return sum(table[j][seq[0]]*terms(seq[1:],left-j)
                       for j in range(int(seq[0]==0),left+1))
        ans += F(terms(factors,k),4*factorial(n)*factorial(m))
    return ans


def check():
    ev = Native()
    count = ev.full()
    tbl = logs(ev)
    expected = json.loads((HERE/'moments.json').read_bytes())
    assert [list(map(str,row)) for row in tbl]==expected['table']
    x = extract(tbl,2,3)
    y = extract(tbl,3,2)
    # Scalar singlet functional on the six surviving slots: evaluate all
    # permutations of the two determinants on the bilinear generators.
    from itertools import permutations
    eps = [(p,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))
           for p in permutations(range(3))]
    # q_i = X_iH^2 + X_iE X_iF, with one copy per flavour.
    coeff = 0
    for p,s in eps:
        for q,t in eps:
            if all(p[i]+q[i] in (0,3) for i in range(3)):
                coeff += s*t*2**sum(p[i]==q[i]==0 for i in range(3))
    assert coeff==-12
    result = -(x-12*y)*coeff*60*120*210
    assert result==F(expected['d3'])
    # Two original, explicitly assembled highest-product traces. These
    # exercise the sign of S and the graded odd-reversal primitive.
    first = [highest_product(N,p,r)['coefficient'] for N,p,r in [(7,4,1),(11,6,3)]]
    # In exp(B q), the q^3 coefficient carries 1/3!. Compute it
    # by multiplying the three powers of the full linear form.
    choices = sum(1 for tr in product(range(3),repeat=3) if len(set(tr))==3)
    assert F(choices*coeff,factorial(3))==-12
    assert first==['-3','-135']
    assert expected['first_distinct_bilinears']==first[1]
    return dict(words=count,original_pair_actions=ev.calls,raw=str(x),marked=str(y),
                determinant=coeff,d3=str(result),native_first_controls=first)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    result = check()
    print(json.dumps(result,indent=2))
