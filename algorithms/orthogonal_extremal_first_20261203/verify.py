"""Exact local calculation for the existing odd-order orthogonal Pfaffian sources.

No source or quantum normalization is changed.  The five first jets are
phi1, phi2, phi3, lambda_plus, lambda_minus.  Their ordering is the tuple
ordering used by the pinned repository, hence phi1 < phi2 < phi3 < minus < plus.
The native superfield pair rule is an attributed physical input.  Its colour
contractions are evaluated here with elementary skew matrices, not Fierz code.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, comb
import argparse
import json


PHI = (0, 1, 2)
PLUS, MINUS = 3, 4
ORDER = (0, 1, 2, 4, 3)
ENTRIES = (((0, 0, 1), (1, 1, -1)), ((0, 1, 1),), ((1, 0, 1),))
ZERO = (0,) * 9


def permutation_sign(items):
    return (-1) ** sum(a > b for i, a in enumerate(items) for b in items[i + 1:])


def exterior_sign(left, right):
    return (-1) ** sum((left >> (i + 1)).bit_count() for i in range(6) if right & (1 << i))


@lru_cache(None)
def canonical_trace(word):
    possible = {}
    parity = sum(x >= 3 for x in word)
    reverse_sign = (-1) ** (len(word) + parity * (parity - 1) // 2)
    for raw, sign in ((word, 1), (word[::-1], reverse_sign)):
        for i in range(len(raw)):
            moved = sum(x >= 3 for x in raw[:i])
            rotation = raw[i:] + raw[:i]
            value = sign * (-1) ** (moved * (parity - moved))
            if rotation in possible and possible[rotation] != value:
                return 0, ()
            possible[rotation] = value
    answer = min(possible, key=lambda w: tuple(ORDER.index(x) for x in w))
    return possible[answer], answer


def orientations(letters):
    return tuple(sorted({canonical_trace(w)[1] for w in set(permutations(letters))
                         if canonical_trace(w)[0]},
                        key=lambda w: tuple(ORDER.index(x) for x in w)))


@lru_cache(None)
def auxiliary_trace(letters):
    states = {(0, 0, 0, ZERO): 1, (1, 1, 0, ZERO): 1}
    for letter in letters:
        following = Counter()
        for (start, end, mask, degree), value in states.items():
            for k, matrix in enumerate(ENTRIES):
                bit = 1 << (3 * (letter - 3) + k) if letter >= 3 else 0
                if mask & bit:
                    continue
                exponent = list(degree)
                if letter < 3:
                    exponent[3 * letter + k] += 1
                for i, j, coefficient in matrix:
                    if end == i:
                        following[start, j, mask | bit, tuple(exponent)] += (
                            value * coefficient * exterior_sign(mask, bit))
        states = {key: value for key, value in following.items() if value}
    result = Counter()
    for (i, j, mask, degree), value in states.items():
        if i == j:
            result[mask, degree] += value
    return {key: value for key, value in result.items() if value}


@lru_cache(None)
def tilings(letters):
    if not letters:
        return (((), 0, 1),)
    result = [((letters[0],) + tail, doubles, sign)
              for tail, doubles, sign in tilings(letters[1:])]
    if letters[:2] in ((PLUS, MINUS), (MINUS, PLUS)):
        direction = 1 if letters[0] == PLUS else -1
        result.extend((tail, doubles + 1, sign * direction)
                      for tail, doubles, sign in tilings(letters[2:]))
    return tuple(result)


@lru_cache(None)
def trace_polynomial(word):
    assert canonical_trace(word) == (1, word)
    result = Counter()
    orbit = {raw[i:] + raw[:i] for raw in (word, word[::-1]) for i in range(len(word))}
    for raw in orbit:
        orientation, canonical = canonical_trace(raw)
        assert canonical == word and orientation
        for letters, doubles, sign in tilings(raw):
            length = len(letters) + doubles
            factor = Fraction(orientation * sign * (-1) ** (length + 1), 2 * length)
            for (mask, degree), coefficient in auxiliary_trace(letters).items():
                result[mask, degree, doubles] += factor * coefficient
    return {key: value for key, value in result.items() if value}


@lru_cache(None)
def determinant_coefficient(order, degree):
    """Coefficient in det(X)^order, by the six permutation multiplicities.

    This avoids the radix-eight exponent encoding and is valid at every order.
    The exponent matrix fixes five of six multiplicities in terms of one.
    """
    if any(sum(degree[3*i:3*i+3]) != order for i in range(3)):
        return 0
    if any(sum(degree[j::3]) != order for j in range(3)):
        return 0
    total = 0
    for a in range(min(degree[0], degree[4], degree[8]) + 1):
        d, f, e = degree[0] - a, degree[4] - a, degree[8] - a
        b, c = degree[1] - e, degree[2] - f
        values = (a, b, c, d, e, f)
        if min(values) < 0 or sum(values) != order:
            continue
        implied = (a+d, b+e, c+f, c+e, a+f, b+d, b+f, c+d, a+e)
        if implied != degree:
            continue
        denominator = 1
        for value in values:
            denominator *= factorial(value)
        total += (-1) ** (d + e + f) * (factorial(order) // denominator)
    return total


@lru_cache(None)
def determinant_functional(order, degree):
    result = determinant_coefficient(order, degree)
    for value in degree:
        result *= factorial(value)
    return result


@lru_cache(None)
def scalar_spectators(counts):
    result = {}
    for choices in product(*(range(n + 1) for n in counts)):
        degree = []
        coefficient = Fraction(1)
        for n, k in zip(counts, choices):
            degree.extend((2*k, n-k, n-k))
            coefficient *= Fraction((-1) ** n * comb(n, k), 2**n)
        result[tuple(degree)] = coefficient
    return result


@lru_cache(None)
def ghost_spectators(count):
    result = {}
    for choices in product((0, 1), repeat=3):
        occupied = sum(choices)
        if occupied > count:
            continue
        coefficient = Fraction(factorial(count), factorial(count - occupied))
        coefficient *= (-2) ** (count - occupied)
        mask = 0
        for take, bit, value in zip(choices, (9, 20, 34), (1, Fraction(1,2), Fraction(1,2))):
            if take:
                coefficient *= value * exterior_sign(mask, bit)
                mask |= bit
        result[mask, count - occupied] = coefficient
    return result


@lru_cache(None)
def source_coefficient(order, doubles, active, ghost_count, scalar_counts):
    total = Fraction()
    for (mask, degree, used), value in trace_polynomial(active).items():
        for (other, additional), ghost_value in ghost_spectators(ghost_count).items():
            if mask & other or mask | other != 63 or used + additional != doubles:
                continue
            prefactor = value * ghost_value * exterior_sign(mask, other)
            for scalar_degree, scalar_value in scalar_spectators(scalar_counts).items():
                exponent = tuple(a + b for a, b in zip(degree, scalar_degree))
                total += prefactor * scalar_value * determinant_functional(order, exponent)
    denominator = factorial(ghost_count)
    for count in scalar_counts:
        denominator *= factorial(count)
    # Six markers cross six odd colour fields, giving (-1)^15.
    return -total / denominator


def odd_trace_scalar_primitives(active):
    """Terms of the odd-trace reversal primitive that can enter Q1.

    Only scalar-scalar interchanges produce a two-flavour fermion.  Every
    other interchange has fewer than three total flavour slots in any pair,
    so its native Q1 action vanishes.  No derivative-free approximation is used.
    """
    word = list(active)
    parity = 1
    result = Counter()
    for end in range(len(word)-1, 0, -1):
        for i in range(end):
            x, y = word[i:i+2]
            swap = -1 if x >= 3 and y >= 3 else 1
            if x < 3 and y < 3 and x != y:
                fermion = (min(x,y), max(x,y))
                sign = parity * (-1)**sum(v >= 3 for v in word[:i]) * (1 if x < y else -1)
                result[tuple(word[:i]) + (fermion,) + tuple(word[i+2:])] += Fraction(sign,2)
            word[i], word[i+1] = y, x
            parity *= swap
    return {word: value for word, value in result.items() if value}


def is_odd(field):
    return isinstance(field, tuple) or field >= 3


@lru_cache(None)
def direct_quantum_coordinate(colours, active, pairs):
    """Native pair_rule evaluated by literal elementary SO(colours) sums.

    For psi_ij and the complementary phi_k the coefficient of (+,-) is
    -epsilon_ijk and that of (-,+) is +epsilon_ijk, in either input order.
    These are the pinned superfield conventions; colour contractions below
    are independently evaluated rather than imported from a Fierz routine.
    """
    import numpy as np
    rotations = []
    for k in range(len(pairs)):
        matrix = np.zeros((colours,colours), dtype=np.int64)
        matrix[2*k,2*k+1] = 1
        matrix[2*k+1,2*k] = -1
        rotations.append(matrix)
    field_values = {}
    label = 0
    for k, pair in enumerate(pairs):
        for field in sorted(set(pair)):
            exterior_label = label if field >= 3 else None
            label += int(exterior_label is not None)
            field_values.setdefault(field, []).append((exterior_label,rotations[k]))

    def assignments(fields):
        for values in product(*(field_values.get(field, []) for field in fields)):
            odd = [index for index, _ in values if index is not None]
            if sorted(odd) == list(range(label)):
                yield permutation_sign(odd), [matrix for _, matrix in values]

    denominator = 0
    for sign, matrices in assignments(tuple(x for pair in pairs for x in pair)):
        value = sign
        for i in range(0,len(matrices),2):
            value *= int((matrices[i] @ matrices[i+1]).trace())
        denominator += value
    assert denominator
    generators = []
    for i,j in combinations(range(colours),2):
        matrix = np.zeros((colours,colours), dtype=np.int64)
        matrix[i,j], matrix[j,i] = 1,-1
        generators.append(matrix)
    result = Fraction()
    for word, primitive_value in odd_trace_scalar_primitives(active).items():
        for i,j in combinations(range(len(word)),2):
            left, right = word[i], word[j]
            fermion = left if isinstance(left,tuple) else right if isinstance(right,tuple) else None
            scalar = right if isinstance(left,tuple) else left
            if fermion is None or isinstance(scalar,tuple) or scalar >= 3 or scalar in fermion:
                continue
            pair_coefficient = -permutation_sign(fermion+(scalar,))
            front = is_odd(left)*sum(is_odd(x) for x in word[:i])
            front += is_odd(right)*sum(is_odd(x) for k,x in enumerate(word[:j]) if k != i)
            rest = [k for k in range(len(word)) if k not in (i,j)]
            for first,second,coefficient in ((PLUS,MINUS,pair_coefficient),(MINUS,PLUS,-pair_coefficient)):
                for sign, matrices in assignments((first,second)+tuple(word[k] for k in rest)):
                    total = 0
                    for generator in generators:
                        x = generator@matrices[0]-matrices[0]@generator
                        y = generator@matrices[1]-matrices[1]@generator
                        if not x.any() or not y.any():
                            continue
                        positions = dict(zip([i,j]+rest,[x,y]+matrices[2:]))
                        matrix = positions[0]
                        for k in range(1,len(word)):
                            matrix = matrix@positions[k]
                        total -= int(matrix.trace())
                    result += primitive_value * (-1)**front * coefficient * sign * total
    return result / denominator


def local_coordinates(colours):
    rows = []
    for pairs in (((MINUS,PLUS),), ((MINUS,PLUS),(MINUS,PLUS))):
        active_letters = PHI + (PLUS,MINUS)*(len(pairs)-1)
        for active in orientations(active_letters):
            rows.append((active,pairs,direct_quantum_coordinate(colours,active,pairs)))
    for scalar in PHI:
        pairs = ((MINUS,PLUS),(scalar,scalar))
        for active in orientations(PHI+(scalar,scalar)):
            rows.append((active,pairs,direct_quantum_coordinate(colours,active,pairs)))
    return rows


def closed_coefficient(colours,power,order):
    assert order % 2 == 1 and power >= order+3
    m, q = (order-1)//2, power-order-3
    scalar = Fraction(factorial(order)*factorial(order+2),6*factorial(m)*8**m)
    return Fraction(3,2)*scalar*Fraction(2**q,factorial(q))*(2*colours-3*power-3*order-1)


def exact_coordinate(colours,power,order,local_rows):
    m, q = (order-1)//2, power-order-3
    assert order % 2 == 1 and q >= 0
    ghost_count = power-order+1
    rows = []
    for active,pairs,quantum in local_rows:
        if not quantum:
            continue
        used_ghosts = sum(PLUS in pair for pair in pairs)
        scalar_counts = [m,m,m]
        for scalar in PHI:
            scalar_counts[scalar] -= pairs.count((scalar,scalar))
        if min(scalar_counts) < 0:
            continue
        value = source_coefficient(order,q,active,ghost_count-used_ghosts,tuple(scalar_counts))
        rows.append({"active":active,"pairs":pairs,"relation":str(value),"quantum":str(quantum),"contribution":str(value*quantum)})
    raw = sum((Fraction(row["contribution"]) for row in rows),Fraction())
    actual = (-1)**ghost_count*raw
    expected = closed_coefficient(colours,power,order)
    return {"colours":colours,"power":power,"marker_order":order,"level":6*power,
            "coefficient":str(actual),"predicted_coefficient":str(expected),"matches":actual==expected,
            "raw_trace_coefficient":str(raw),"terms":rows,
            "scope":"Exact selected classical-quotient coordinate; a zero alone is not a zero full d1."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',nargs=3,type=int,action='append',metavar=('N','P','R'))
    parser.add_argument('--out')
    parser.add_argument('--known-controls',action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('Assertions are required.')
    cases = args.case or []
    if args.known_controls:
        cases += [(p+3,p,1) for p in range(4,15)]
        cases += [(p+4,p,1) for p in range(4,15)]
        cases += [(17,9,3),(18,10,3)]
    if not cases:
        parser.error('Supply --known-controls or at least one --case N P R.')
    # Three-letter coordinates are affine in N; two-output coordinates have
    # no empty colour loop.  These two literal generator sums fix the local
    # polynomial completely once those topology bounds are established.
    controls = {n:local_coordinates(n) for n in (7,11)}
    assert [(a,p) for a,p,_ in controls[7]] == [(a,p) for a,p,_ in controls[11]]
    results = []
    for n,p,r in cases:
        local = []
        for (active,pairs,a),(_,_,b) in zip(controls[7],controls[11]):
            if len(pairs)==2:
                assert a==b
            local.append((active,pairs,a+Fraction(n-7,4)*(b-a)))
        result = exact_coordinate(n,p,r,local)
        assert result['matches'], result
        results.append(result)
    record = {"native_kernel":"Attributed pinned superfield pair rule; independent literal SO generator contractions.",
              "local_controls":{str(n):[{"active":a,"pairs":p,"coefficient":str(c)} for a,p,c in rows]
                                for n,rows in controls.items()},
              "cases":results}
    rendered = json.dumps(record,indent=2)+'\n'
    if args.out:
        from pathlib import Path
        Path(args.out).write_text(rendered)
    else:
        print(rendered,end='')


if __name__=='__main__':
    main()
