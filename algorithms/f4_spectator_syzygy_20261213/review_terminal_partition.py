"""Independent local exact review of the terminal additive split.
No native cochains are selected or removed.
"""
from fractions import Fraction as F
from random import Random
from itertools import product
from collections import Counter

# Enumerate the Euclidean root character by coordinate-type predicates.
weights=[v for v in product(range(-2,3),repeat=4)
         if (sum(x*x for x in v),sum(x!=0 for x in v)) in ((4,1),(8,2),(4,4))
         and (all(x%2==0 for x in v) or all(abs(x)==1 for x in v))]
assert len(weights)==48
weights += [(0,0,0,0)]*4
counts=Counter(tuple(a+b for a,b in zip(x,y)) for x,y in product(weights,repeat=2))
assert sum(counts.values())==2704
assert counts[(-2,2,0,0)]==22 and counts[(-4,0,0,0)]==7 and counts[(-2,0,0,0)]==28
rng=Random(18122026)
checks=0
for trial in range(64):
    n=70;s=n-22
    edges=[[(rng.randrange(i+1,n),F(rng.randrange(-9,10),rng.randrange(1,8))) for _ in range(12)] for i in range(s)]
    terminals=[[F(rng.randrange(-17,18),rng.randrange(1,9)) for _ in range(5)] for _ in range(22)]
    result=[[F(0)]*5 for _ in range(s)]
    for group in range(11):
        vals=[[F(0)]*5 for _ in range(n)]
        for j in range(group,22,11):vals[s+j]=terminals[j][:]
        for i in reversed(range(s)):
            vals[i]=[sum(c*vals[j][k] for j,c in edges[i]) for k in range(5)]
            for k in range(5):result[i][k]+=vals[i][k]
    for start in range(s):
        coeff=[F(0)]*n;coeff[start]=F(1)
        for i in range(start,s):
            for j,c in edges[i]:coeff[j]+=coeff[i]*c
        expected=[sum(coeff[s+j]*terminals[j][k] for j in range(22)) for k in range(5)]
        assert result[start]==expected
        checks+=5
assert checks==15360
print('terminal mark counts:',[counts[d] for d in [(-2,2,0,0),(-4,0,0,0),(-2,0,0,0)]])
print('exact independent rational comparisons:',checks)
