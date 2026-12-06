"""Compute the unsigned colour-Cartan target by Weyl averaging and independent flavour characters."""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path

from flint import fmpz_mat

from flavour_spectrum import flavour_weights


def weyl_elements(group):
    for perm in permutations(range(3)):
        if group == "G2":
            for sign in (1,-1):
                # e1-e3, e2-e3 span the permutation representation of trace zero.
                matrix = [[sign*(int(i==perm[j])-int(i==perm[2])) for j in range(2)] for i in range(2)]
                yield perm, (sign,)*3, fmpz_mat(matrix)
        elif group == "Sp3":
            for signs in product((1,-1), repeat=3):
                yield perm, signs, fmpz_mat([[signs[j]*int(i==perm[j]) for j in range(3)] for i in range(3)])
        else:
            raise ValueError("Unsupported colour Weyl representation")


def exterior_character(group, perm, signs):
    # det(1+t*g) in the three-dimensional signed permutation representation.
    poly = [1]
    seen = set()
    for start in range(3):
        if start in seen:
            continue
        i, length, sign = start, 0, 1
        while i not in seen:
            seen.add(i)
            length += 1
            sign *= signs[i]
            i = perm[i]
        extended = poly + [0]*length
        for j,c in enumerate(poly):
            extended[j+length] -= (-1)**length*sign*c
        poly = extended
    if group == "G2":
        reduced = [1]
        for j in range(1,3):
            reduced.append(poly[j]-signs[0]*reduced[-1])
        if signs[0]*reduced[-1] != poly[-1]:
            raise ArithmeticError("The scalar line did not split from the permutation representation")
        poly = reduced
    return tuple(poly)


@cache
def symmetric(exterior, n):
    if n < 0:
        return 0
    if n == 0:
        return 1
    return sum((-1)**(j+1)*c*symmetric(exterior,n-j) for j,c in enumerate(exterior) if j)


@cache
def shapes(degree, slots):
    return [w for w in product(range(degree+1),repeat=slots)
            if sum(w)==degree and all(i>=j for i,j in zip(w,w[1:]))]


@cache
def schur(exterior, shape):
    if not shape:
        return 1
    return int(fmpz_mat([[symmetric(exterior,n-i+j) for j in range(len(shape))]
                         for i,n in enumerate(shape)]).det())


def direct(exterior, weight, spin):
    rank = len(exterior)-1
    total = 0
    for odd in product(range(rank+1),repeat=3):
        count = sum(odd)
        strengths, remainder = divmod(spin-count,2)
        if remainder or strengths < 0:
            continue
        scalars = [n-strengths-count+f for n,f in zip(weight,odd)]
        if min(scalars) < 0:
            continue
        total += symmetric(exterior,strengths)*prod(exterior[f] for f in odd)*prod(symmetric(exterior,n) for n in scalars)
    return total


@cache
def flavour(shape):
    return flavour_weights(shape)


def schur_weights(exterior, degree, spin):
    ordinary = Counter()
    rank = len(exterior)-1
    for strengths in range(spin//2+1):
        fermions = spin-2*strengths
        scalars = degree-2*fermions-3*strengths
        if scalars<0 or fermions>3*rank:
            continue
        for upper in shapes(scalars,3):
            if any(upper[rank:]):
                continue
            left = schur(exterior,upper)*symmetric(exterior,strengths)
            if not left:
                continue
            for lower in shapes(fermions,3):
                if lower[0]>rank:
                    continue
                transpose = tuple(sum(row>j for row in lower) for j in range(lower[0]))
                coefficient = left*schur(exterior,transpose)
                if coefficient:
                    for u,m in flavour(upper).items():
                        for v,n in flavour(lower).items():
                            weight = tuple(a-b+fermions+strengths for a,b in zip(u,v))
                            ordinary[weight] += coefficient*m*n
    return ordinary


def calculate(group):
    degree = 15
    highest = shapes(degree,3)
    ordinary_weights = [(i,j,degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
    cycle_types, matrix_types = Counter(), Counter()
    for permutation, signs, matrix in weyl_elements(group):
        cycle_types[exterior_character(group,permutation,signs)] += 1
        # Exterior-power traces from the actual matrices' principal minors.
        exterior = [1]
        for k in range(1,matrix.nrows()+1):
            exterior.append(sum(int(fmpz_mat([[matrix[i,j] for j in select] for i in select]).det())
                                for select in combinations(range(matrix.nrows()),k)))
        matrix_types[tuple(exterior)] += 1
    order = sum(cycle_types.values())
    if order != {"G2":12,"Sp3":48}[group] or cycle_types != matrix_types:
        raise ArithmeticError("The signed cycle and matrix characters disagree")
    rows = []
    for spin in range(11):
        counts = {w:sum(n*direct(e,w,spin) for e,n in cycle_types.items()) for w in ordinary_weights}
        other = Counter()
        for exterior,n in matrix_types.items():
            for w,m in schur_weights(exterior,degree,spin).items():
                other[w] += n*m
        if counts != {w:other[w] for w in ordinary_weights} or any(v<0 or v%order for v in counts.values()):
            raise ArithmeticError(("The symmetric/exterior Cauchy decomposition differs",group,spin))
        for w in counts:
            counts[w] //= order
        multiplicities = []
        for w in highest:
            value = 0
            for order_rho in permutations((2,1,0)):
                shifted = tuple(i+r-s for i,r,s in zip(w,(2,1,0),order_rho))
                value += (-1)**sum(i<j for i,j in combinations(order_rho,2))*counts.get(shifted,0)
            if value<0:
                raise ArithmeticError("A negative flavour multiplicity cannot occur")
            if value:
                multiplicities.append((w,value))
        if any(counts[v]!=sum(m*flavour(w)[v] for w,m in multiplicities) for v in ordinary_weights):
            raise ArithmeticError("The flavour sum does not reconstruct the averaged ordinary character")
        rows.append(dict(spin=spin,dimension=sum(counts.values()),highest=multiplicities))
    return dict(group=group,level=2*degree,weyl_order=order,ordinary_weights=len(ordinary_weights),rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    out=p.add_mutually_exclusive_group(required=True)
    out.add_argument("--out",type=Path)
    out.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.group)
    encoded=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.verify:
        if encoded!=a.verify.read_bytes():
            raise ArithmeticError("The colour-Cartan character differs")
    else:
        a.out.write_bytes(encoded)
    print([(r["spin"],r["dimension"]) for r in result["rows"]])
