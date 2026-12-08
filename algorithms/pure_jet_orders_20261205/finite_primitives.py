"""Exact classical preimages of maximal SU traces after all finite-colour identities."""
from fractions import Fraction
from functools import lru_cache

from cochains import Space, cochain, trace_coordinates
from inventory import profiles
from maximal import diagonal_dimension


def accumulate(out, vector, factor):
    for k,value in vector.items():
        new=out.get(k,0)+factor*value
        if new:
            out[k]=new
        else:
            out.pop(k,None)


def coordinates(target, expr):
    out={}
    for word,c in expr.items():
        for i,v in target.finite[word]:
            value=out.get(i,0)+v*c
            if value:
                out[i]=value
            else:
                out.pop(i,None)
    return out


def vanishes(n,expr):
    if not expr:
        return True
    # The finite relation test needs only the words actually in the residual.
    sectors={}
    for word,c in expr.items():
        content=tuple(sorted(l for tr in word for l in tr))
        sectors.setdefault(content,{})[word]=c
    for content,poly in sectors.items():
        packet=trace_coordinates(n,content,sorted(poly))
        if coordinates(Space({"sectors":[packet]}),poly):
            return False
    return True


@lru_cache(maxsize=2)
def classical_chart(n,weight):
    from fortuity.full.words import multitraces_with_letters
    from su_trace_adapter_v1 import differential
    target=Space(cochain(n,weight,sum(weight)))
    rank=len(target.basis)-diagonal_dimension(n,weight)
    pivots={}
    for profile in profiles(weight,1):
        for source in sorted(multitraces_with_letters(profile,len(profile))):
            if len(pivots)==rank:
                return target,pivots
            image=coordinates(target,differential({source:1}))
            primitive={source:Fraction(1)}
            for i in sorted(pivots):
                coefficient=image.get(i,0)
                if coefficient:
                    reduced,witness=pivots[i]
                    accumulate(image,reduced,-coefficient)
                    accumulate(primitive,witness,-coefficient)
            if image:
                i=min(image)
                scale=image[i]
                pivots[i]=({k:v/scale for k,v in image.items()},
                           {w:c/scale for w,c in primitive.items()})
    if len(pivots)!=rank:
        raise ArithmeticError("Original finite Q0 columns disagree with the maximal cohomology")
    return target,pivots


def finite_preimage(n,weight,expr):
    target,pivots=classical_chart(n,tuple(weight))
    remainder=coordinates(target,expr)
    primitive={}
    for i in sorted(pivots):
        c=remainder.get(i,0)
        if c:
            row,witness=pivots[i]
            accumulate(remainder,row,-c)
            accumulate(primitive,witness,c)
    if remainder:
        raise ValueError("The supplied maximal target is outside the finite classical image")
    return primitive
