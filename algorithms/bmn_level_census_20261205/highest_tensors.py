"""Integral highest-weight coefficients for ordered scalar and matter-fermion flavour slots."""
from collections import Counter
from functools import lru_cache
from math import gcd


def root_action(tensor, scalars, row, column):
    result = Counter()
    for word, coefficient in tensor.items():
        for i, value in enumerate(word):
            match, replacement, sign = ((column, row, 1) if i < scalars else (row, column, -1))
            if value == match:
                result[word[:i] + (replacement,) + word[i+1:]] += sign*coefficient
    return {w:c for w,c in result.items() if c}


def append_sum(terms):
    result = Counter()
    for vector, component, coefficient in terms:
        for word, value in vector.items():
            result[word + (component,)] += coefficient*value
    divisor = 0
    for value in result.values():
        divisor = gcd(divisor, value)
    if not divisor:
        raise ArithmeticError("A permitted tensor-product summand vanished")
    return {word: c//divisor for word, c in result.items() if c}


@lru_cache(maxsize=192)
def highest_tensors(scalars, fermions, weight):
    if (min(weight) < 0 or weight[0] < weight[1] or weight[1] < weight[2]
            or sum(weight) != scalars + 2*fermions):
        return ()
    if not scalars and not fermions:
        return ({():1},)
    dual = fermions > 0
    before_scalars = scalars if dual else scalars-1
    before_fermions = fermions-1 if dual else 0
    components = (2,1,0) if dual else (0,1,2)
    first, second = (1,0) if dual else (0,1)
    sign = 1 if dual else -1
    result = []
    for depth, component in enumerate(components):
        shift = tuple(int((j != component) if dual else (j == component)) for j in range(3))
        previous = tuple(w - d for w, d in zip(weight,shift))
        first_gap = previous[first] - previous[first+1]
        second_gap = previous[second] - previous[second+1]
        for source in highest_tensors(before_scalars,before_fermions,previous):
            if depth==0:
                result.append({w+(component,):c for w,c in source.items()})
                continue
            first_lower = root_action(source,before_scalars,first+1,first)
            if depth==1:
                result.append(append_sum(((source,component,first_gap),
                                          (first_lower,components[0],sign))))
                continue
            second_lower = root_action(source,before_scalars,second+1,second)
            first_second = root_action(second_lower,before_scalars,first+1,first)
            second_first = root_action(first_lower,before_scalars,second+1,second)
            shift_sum = first_gap + second_gap + 1
            result.append(append_sum(((source,component,second_gap*shift_sum),
                                      (second_lower,components[1],sign*shift_sum),
                                      (first_second,components[0],second_gap+1),
                                      (second_first,components[0],-second_gap))))
    return tuple(result)


def check_tensor_product(scalars, fermions, weight, tensors):
    # Straight weight enumeration and the Weyl denominator use neither the
    # parent shapes nor the lowering operators in the construction.
    from itertools import combinations, permutations, product
    from singlet_contractions import independent
    counts=Counter()
    for word in product(range(3),repeat=scalars+fermions):
        w=tuple(word[:scalars].count(i)+fermions-word[scalars:].count(i) for i in range(3))
        counts[w]+=1
    rho=(2,1,0)
    expected=0
    for order in permutations(rho):
        shifted=tuple(a+b-c for a,b,c in zip(weight,rho,order))
        expected+=(-1)**sum(i<j for i,j in combinations(order,2))*counts[shifted]
    if expected!=len(tensors):
        raise ArithmeticError("The flavour tensor multiplicity disagrees with the Weyl character")
    basis={}
    for tensor in tensors:
        if (root_action(tensor,scalars,0,1) or root_action(tensor,scalars,1,2)
                or not independent(tensor,basis,251)):
            raise ArithmeticError("Highest-weight equations or flavour independence failed")
    return expected
