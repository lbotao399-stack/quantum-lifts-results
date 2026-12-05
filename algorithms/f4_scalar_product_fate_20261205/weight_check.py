"""Independent scalar multiplicities using ordinary weights and the F4 Weyl denominator."""
from collections import Counter, deque
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import factorial, prod
from pathlib import Path


def roots():
    result = list(product((-1, 1), repeat=4))
    for count in (1, 2):
        for slots in combinations(range(4), count):
            for signs in product((-2, 2), repeat=count):
                vector = [0]*4
                for i, v in zip(slots, signs):
                    vector[i] = v
                result.append(tuple(vector))
    return tuple(result)


ROOTS = roots()
SIMPLE = ((0, 2, -2, 0), (0, 0, 2, -2), (0, 0, 0, 2), (1, -1, -1, -1))


def fold(weight):
    return tuple(sorted(map(abs, weight), reverse=True))


def weyl_denominator():
    positive = [v for v in ROOTS if next(x for x in v if x) > 0]
    rho = tuple(sum(v[i] for v in positive)//2 for i in range(4))
    if rho != (11, 5, 3, 1):
        raise ArithmeticError("F4 Weyl vector mismatch")
    signs = {rho: 1}
    pending = deque([rho])
    while pending:
        w = pending.popleft()
        for root in SIMPLE:
            numer = 2*sum(x*y for x, y in zip(w, root))
            denom = sum(x*x for x in root)
            if numer % denom:
                raise ArithmeticError("Nonintegral Weyl step")
            target = tuple(x - (numer//denom)*y for x, y in zip(w, root))
            if target not in signs:
                signs[target] = -signs[w]
                pending.append(target)
            elif signs[target] != -signs[w]:
                raise ArithmeticError("Inconsistent Weyl sign")
    if len(signs) != 1152 or len(set(ROOTS)) != 48:
        raise ArithmeticError("F4 root system mismatch")
    result = Counter()
    for w, sign in signs.items():
        result[fold(tuple(x-y for x, y in zip(rho, w)))] += sign
    return {key: v for key, v in result.items() if v}


DENOMINATOR = weyl_denominator()


@cache
def weight(cycles, dominant):
    if not cycles:
        return int(not any(dominant))
    degree = sum(cycles)
    if dominant[0] > 2*degree or sum(dominant) > 4*degree:
        return 0
    k, tail = cycles[-1], cycles[:-1]
    ans = 4*weight(tail, dominant)
    for root in ROOTS:
        ans += weight(tail, fold(tuple(x-k*y for x, y in zip(dominant, root))))
    return ans


@cache
def singlets(cycles):
    return sum(sign*weight(cycles, w) for w, sign in DENOMINATOR.items())


@cache
def cycles_of(n, maximum=None):
    if not n:
        return ((),)
    upper = n if maximum is None else min(n, maximum)
    return tuple((i,)+rest for i in range(1, upper+1)
                 for rest in cycles_of(n-i, i))


@cache
def bosonic(n):
    return [(c, Fraction(1, prod(k**v * factorial(v) for k, v in Counter(c).items())))
            for c in cycles_of(n)]


@cache
def fixed_weight(counts, marked):
    if min(counts) < 0:
        return 0
    result = Fraction(0)
    for factors in product(*(bosonic(n) for n in counts)):
        cycles = tuple(sorted(sum((factor[0] for factor in factors), (1,) if marked else ())))
        result += prod(factor[1] for factor in factors) * singlets(cycles)
    if result.denominator != 1 or result < 0:
        raise ArithmeticError("Invalid colour-singlet weight")
    return int(result)


def character_dimension(shape, marked):
    total = 0
    for order in permutations(range(4)):
        sign = (-1)**sum(v > w for i, v in enumerate(order) for w in order[i+1:])
        counts = tuple(n+w-i for i, (n, w) in enumerate(zip(shape, order)))
        for pair in (combinations(range(4), 2) if marked else [()]):
            reduced = tuple(sorted(n-(i in pair) for i, n in enumerate(counts)))
            total += sign*fixed_weight(reduced, marked)
    return total


if __name__ == "__main__":
    expected = json.loads(Path(__file__).with_name("characters.json").read_bytes())
    results = []
    for sector in expected["sectors"]:
        if "all_scalar" not in sector:
            continue
        shape = sector["ordinary_shape"]
        dims = [character_dimension(shape, flag) for flag in (True, False)]
        if dims != [sector["one_marked"], sector["all_scalar"]]:
            raise ArithmeticError((shape, dims, sector))
        results.append([shape, dims])
    print(json.dumps({"Weyl_group_order": 1152, "weight_space_check": results}))
