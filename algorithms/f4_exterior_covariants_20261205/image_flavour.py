"""Resolve the native incoming image into both independent middle colour covariants."""
from collections import Counter
from functools import cache

from flavour import highest_two
from coupling import act, highest


def add(table, other, scale):
    for term,c in other.items():
        table[term] += scale*c


def project(first, second):
    # For a middle cochain, the 23 coefficient is four times its 4431 highest
    # covariant. Subtract its contribution to the 12 coefficient before extracting 4332.
    lower = Counter()
    add(lower, second, 4)
    add(lower, act(first,1,3), -1)
    add(lower, act(act(first,1,2),2,3), -1)
    return first, {k:c for k,c in lower.items() if c}


@cache
def third_coefficients(shape, projected=True):
    rule = highest(tuple(map(int,shape)),3)
    raw = []
    for residual in ((2,3),(1,2)):
        terms = Counter()
        for c,triple,columns in rule["terms"]:
            for j,letter in enumerate(triple):
                if tuple(triple[:j]+triple[j+1:]) == residual:
                    terms[tuple(map(tuple,columns))+((letter,),)] += (-1)**j*c
        raw.append({k:c for k,c in terms.items() if c})
    if not projected:
        return tuple(raw)
    result = project(*raw)
    if any(act(t,i+1,i) for t in result for i in range(3)):
        raise ArithmeticError("A third-jet image coefficient is not highest")
    return result


@cache
def exterior_coefficients(shape, parity, projected=True):
    rule = highest_two(tuple(map(int,shape)),parity)
    raw = []
    for q in ((2,3),(1,2)):
        raw.append({tuple(map(tuple,cols))+(tuple(pair[0]),):2*c
                    for c,pair,cols in rule["terms"] if tuple(pair[1])==q})
    if not projected:
        return tuple(raw)
    result = project(*raw)
    padded = tuple(map(int,shape))+(0,)*(4-len(shape))
    for component, wanted in zip(result,((4,4,3,1),(4,3,3,2))):
        if component and any(act(component,i+1,i) for i in range(3)):
            raise ArithmeticError("The reconstructed incoming colour covariant is not highest")
        for terms in component:
            if tuple(sum(i in col for col in terms) for i in range(4))!=wanted:
                raise ArithmeticError("Incorrect resolved middle weight")
        vertical = all(u-v in (0,1) for u,v in zip(wanted,padded))
        if component and not vertical:
            raise ArithmeticError("The image violates the two-slot vertical-strip rule")
    return result


if __name__=="__main__":
    from traces import SECTORS
    for shape,parity in SECTORS:
        raw = exterior_coefficients(shape,parity,False)
        both = exterior_coefficients(shape,parity,True)
        print(shape,parity,[len(x) for x in raw],[len(x) for x in both])
