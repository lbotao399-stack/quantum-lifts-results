"""A rational functional on the actual SO terminal relations through order three.

States 0, 1, 2 are Tr(LM w), the scalar-independent part of Tr(w), and
the coefficient of the 00 scalar bilinear in Tr(w). The labels of w are
the three scalars. All normalizations are those of the native trace.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import factorial
import json
from pathlib import Path
import sys


def orientation(i,j):
    if i==j:
        return 0
    return 1 if (j-i)%3==1 else -1


def words(i,j,k):
    if not i+j+k:
        yield ()
    if i:
        for tail in words(i-1,j,k):
            yield (0,)+tail
    if j:
        for tail in words(i,j-1,k):
            yield (1,)+tail
    if k:
        for tail in words(i,j,k-1):
            yield (2,)+tail


class Evaluation:
    def __init__(self,N):
        self.N = N
        self.trace = cache(self._trace)

    def _trace(self,state,w):
        if not w:
            return (1,self.N,0)[state]
        if state==2 and w==(0,0):
            return 1
        n = w.count(1)
        if w.count(2)!=n or len(w)!=3*n+2*(state==2):
            return 0
        # Apply the flavour shear changing 1 to 2 after replacing one
        # occurrence of 2 by 1. Subtract every swapped value by telescoping.
        j = w.index(2)
        value = 0
        for i in range(len(w)):
            if w[i]!=1:
                continue
            a,c = sorted((i,j))
            v = list(w)
            for h in (*range(a,c),*range(c-2,a-1,-1)):
                value += self.exchange(state,tuple(v[h:]+v[:h]))
                v[h],v[h+1] = v[h+1],v[h]
        return F(value,n+1)

    def exchange(self,state,w):
        sign = orientation(*w[:2])
        if not sign:
            return 0
        value = 0
        tr = self.trace
        for j in range(2,len(w)):
            if w[j]!=3-w[0]-w[1]:
                continue
            a,b = w[2:j],w[j+1:]
            if state==0:
                value -= tr(0,a)*tr(0,b)
            else:
                value -= tr(0,a)*tr(state,b)+tr(state,a)*tr(0,b)
                if state==1:
                    value += 4*(-1)**len(a)*tr(0,a[::-1]+b)
        return 2*sign*value

    def check(self):
        count = 0
        for state in range(3):
            for n in range(1,4):
                symmetric = 0
                for w in words(n+2*(state==2),n,n):
                    v = self.trace(state,w)
                    count += 1
                    symmetric += v
                    assert v==self.trace(state,w[1:]+w[:1])
                    assert v==(-1)**len(w)*self.trace(state,w[::-1])
                    assert v-self.trace(state,(w[1],w[0])+w[2:])==self.exchange(state,w)
                assert not symmetric
        return count

    def log(self,r,state):
        n = 3*r+2*(state==2)
        value = extra = 0
        # Auxiliary H is diagonal. E and F must alternate cyclically.
        for positions in combinations(range(n),2*r):
            for start in (0,1):
                w = [0]*n
                for k,j in enumerate(positions):
                    w[j] = 1+(start+k)%2
                row = start
                s = placements = 1
                for j in w:
                    if j:
                        row = 1-row
                    elif row:
                        s = -s
                    # A second H between the unmarked letters.
                    placements += 1 if row==start else -1
                z = s*self.trace(state,tuple(w))
                value += z
                extra += z*placements
        if state==0:
            return (-1)**n*value,(-1)**n*F(extra,2)
        return (-1)**(n+1)*F(value,2*n)

    def table(self):
        rows = [(0,F(-1,2),1,2)]
        for k in range(1,4):
            mixed,marked = self.log(k,0)
            rows.append((self.log(k,1),self.log(k,2),marked,mixed))
        return rows


def mul(a,b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4)]


def power(a,n):
    u = [1,0,0,0]
    for _ in range(n):
        u = mul(u,a)
    return u


def series(table,m,h):
    a,b,c,d = map(list,zip(*table))
    exp = [1]
    for i in range(1,4):
        exp.append(F(sum(j*a[j]*exp[i-j] for j in range(1,i+1)),i))
    out = mul(mul(exp,power(b,h)),mul(power(c,3),power(d,m)))
    return [F(v,4*factorial(m)) for v in out]


def extracted(N,p,r):
    m = p-r-3
    h = 3*(r-3)//2
    assert r in (3,5)
    ev = Evaluation(N)
    tab = ev.table()
    raw = series(tab,m,h)[3]
    marked = series(tab,m+1,h)[2]
    scale = F(2*N-3*p-3*r-1,2)*(m+1)
    determinant = factorial(r)*factorial(r+1)*factorial(r+2)//2
    bilinear = F(-12,144) if r==5 else F(1)
    return dict(N=N,p=p,r=r,table=[list(map(str,line)) for line in tab],
                raw=str(raw),marked=str(marked),marked_factor=str(scale),
                corrected=str(raw+scale*marked),
                d3=str(-determinant*bilinear*(raw+scale*marked)))


def run():
    out = extracted(19,10,5)
    out['words_tested'] = Evaluation(19).check()
    first = series(Evaluation(11).table(),0,3)[1]
    assert -60*(-12)*first == -135
    out['first_distinct_bilinears'] = str(-60*(-12)*first)
    out['controls'] = []
    for p in range(6,14):
        v = extracted(p+5,p,3)
        expected = F(720*2**(p-6)*(p-2)*(p*p-7*p+9),factorial(p-6))
        assert v['d3']==str(expected)
        out['controls'].append([p+5,p,str(expected)])
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    result = run()
    text = json.dumps(result,sort_keys=True,indent=2)+'\n'
    path = Path(__file__).resolve().with_name('moments.json')
    if sys.argv[1:]==['--write']:
        path.write_text(text)
    else:
        assert path.read_text()==text
    print(result)
