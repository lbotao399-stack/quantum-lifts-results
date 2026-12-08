"""Exact divided-Taylor coefficients of the displaced fan in the native Q1 convention."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod


@lru_cache(256)
def routes(n):
    # A signed index encodes a factor r_j or 1-r_j. The two lists contain
    # the monomials multiplying each input displacement at the two endpoints.
    left, right = [], []
    for i in range(n):
        def current(j):
            return ((2*i,) if i else ()) + tuple(-2*k for k in range(i+1,j+1))
        left.append(tuple(tuple(2*k+1 for k in range(j))+(-(2*j+1),)+current(j)
                          for j in range(i,n)))
        right.append(((2*n,)+current(n-1),))
    left.append((tuple(2*k+1 for k in range(n)),))
    right.append(((-2*n,),))
    return tuple(left+right)


def beta(a,b):
    """Integral of x^a (1-x)^b over the unit interval."""
    return Fraction(factorial(a)*factorial(b),factorial(a+b+1))


@lru_cache(32768)
def integral(n, powers):
    direct, complement = powers[:2*n],powers[2*n:]
    value = Fraction(1)
    for j in range(1,n):
        odd,even = 2*j-2,2*j-1
        value *= beta(n-j+direct[odd],complement[odd])
        value *= beta(1+direct[even],j-1+complement[even])
    a,b = direct[-2],complement[-2]
    c,d = n-1+direct[-1],complement[-1]
    # On the last triangle, z=1-x-y gives (1-x)^b(1-y)^d=(y+z)^b(x+z)^d.
    numerator = sum(comb(b,h)*comb(d,l)*factorial(a+l)*factorial(c+h)*factorial(b+d-h-l)
                    for h in range(b+1) for l in range(d+1))
    return value*Fraction(numerator,factorial(a+b+c+d+2))


@lru_cache(32768)
def moment(left,right):
    n = len(left)-1
    if n<1 or len(right)!=n+1 or any(type(t)!=int or t<0 for t in left+right):
        raise ValueError("Both lists must give the nonnegative input exponents of an ordered fan")
    terms={tuple([0]*(4*n)):1}
    for count,paths in zip(left+right,routes(n),strict=True):
        indices=[[v-1 if v>0 else 2*n-v-1 for v in path] for path in paths]
        for _ in range(count):
            new=Counter()
            for powers,c in terms.items():
                for path in indices:
                    updated=list(powers)
                    for j in path:
                        updated[j]+=1
                    new[tuple(updated)]+=c
            terms=new
    return factorial(n)**3*(n+1)*sum(c*integral(n,powers) for powers,c in terms.items())


@lru_cache(16384)
def jet_terms(jets):
    n=len(jets)-1
    if n<1 or any(len(j)!=2 or any(type(x)!=int or x<0 for x in j) for j in jets):
        raise ValueError("An ordered fan requires two nonnegative Taylor indices per input")
    result=defaultdict(Fraction)
    choices=[tuple(product(range(a+1),range(b+1))) for a,b in jets]
    for split in product(*choices):
        remaining=tuple((a-i,b-j) for (a,b),(i,j) in zip(jets,split,strict=True))
        weight=moment(tuple(i+j for i,j in split),tuple(i+j for i,j in remaining))
        weight/=prod(factorial(i)*factorial(j) for i,j in split+remaining)
        a,b=map(sum,zip(*split))
        c,d=map(sum,zip(*remaining))
        for k in range(n+1):
            orders=(a+n-k,b+k,c+k,d+n-k)
            result[orders]+=(-1)**k*comb(n,k)*weight*prod(map(factorial,orders))
    return tuple((value,(a,b),(c,d)) for (a,b,c,d),value in sorted(result.items()) if value)
