"""Check displaced endpoint moments by expanding the two currents in ordinary monomials."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb,factorial


def multiply(left,right):
    result=Counter()
    for a,c in left.items():
        for b,d in right.items():
            result[tuple(x+y for x,y in zip(a,b,strict=True))]+=c*d
    return {k:v for k,v in result.items() if v}


def add(left,right):
    result=Counter(left)
    result.update(right)
    return {k:v for k,v in result.items() if v}


@lru_cache(64)
def coefficients(n):
    zero=(0,)*(2*n)
    one={zero:1}
    variables=[{tuple(int(i==j) for i in range(2*n)):1} for j in range(2*n)]
    complements=[add(one,{k:-v for k,v in r.items()}) for r in variables]
    current=[one]
    unspent=one
    first=[{} for _ in range(n+1)]
    for j in range(n):
        stop=multiply(unspent,complements[2*j])
        for i,c in enumerate(current):
            first[i]=add(first[i],multiply(stop,c))
        unspent=multiply(unspent,variables[2*j])
        if j<n-1:
            current=[multiply(c,complements[2*j+1]) for c in current]+[variables[2*j+1]]
    first[-1]=unspent
    last=[multiply(c,variables[-1]) for c in current]+[complements[-1]]
    for endpoint in (first,last):
        total={}
        for c in endpoint:
            total=add(total,c)
        if total!=one:
            raise ArithmeticError("Translated coordinates fail the common-translation identity")
    return first,last


@lru_cache(65536)
def monomial(n,powers):
    value=Fraction(factorial(n)**3*(n+1)*factorial(powers[-2])*factorial(n-1+powers[-1]),
                   factorial(n+1+powers[-2]+powers[-1]))
    for j in range(1,n):
        a,b=powers[2*j-2:2*j]
        value*=Fraction(factorial(b+1)*factorial(j-1),(a+n-j+1)*factorial(b+j+1))
    return value


@lru_cache(8192)
def direct(n,left,right):
    first,last=coefficients(n)
    poly={(0,)*(2*n):1}
    for i in left:
        poly=multiply(poly,first[i])
    for i in right:
        poly=multiply(poly,last[i])
    return sum(c*monomial(n,p) for p,c in poly.items())


def mixed_jets(n,plus,minus):
    """One plus derivative at spoke plus and one minus derivative at spoke minus."""
    result=Counter()
    for a,b in product((0,1),repeat=2):
        left=tuple(i for i,flag in ((plus,a),(minus,b)) if flag)
        right=tuple(i for i,flag in ((plus,a),(minus,b)) if not flag)
        value=direct(n,left,right)
        for k in range(n+1):
            first,last=(n-k+a,k+b),(k+1-a,n-k+1-b)
            term=value*(-1)**k*comb(n,k)
            for j in first+last:
                term*=factorial(j)
            result[first,last]+=term
    return {k:v for k,v in result.items() if v}
