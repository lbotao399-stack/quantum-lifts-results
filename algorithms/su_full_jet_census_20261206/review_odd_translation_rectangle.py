"""Replay the seven translated Cartan polynomials by left superderivatives."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import comb, lcm
from pathlib import Path

from flint import fmpq

from cartan_dressings import Diagonal
from degree_ten_census import digest, read
from low_levels import native
from review_low_levels import as_word
from schur_characters import branching


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def packed_trace(diagonal, trace):
    rational = diagonal.expression(trace)
    denominator = lcm(*(int(c.q) for c in rational.values()))
    mask = (1 << diagonal.width)-1
    out = {}
    for (packed, odd), c in rational.items():
        even = []
        while packed:
            i = ((packed & -packed).bit_length()-1)//diagonal.width
            power = (packed >> (i*diagonal.width)) & mask
            even.extend([i]*power)
            packed -= power << (i*diagonal.width)
        out[tuple(even), odd] = int(c*denominator)
    return out, denominator


def variable_images(variables, direction, flavour, operation):
    lookup = {v:i for i,v in enumerate(variables)}
    changes = {}
    for i, ((a,b,slots),colour) in enumerate(variables):
        coordinates = [a,b]
        if operation == "forward":
            if flavour not in slots:
                continue
            position = slots.index(flavour)
            sign = (-1)**(len(slots)-1-position)
            new_slots = slots[:position]+slots[position+1:]
            coordinates[direction] += 1
            value = sign*coordinates[direction]
        else:
            if flavour in slots:
                continue
            if operation == "reverse":
                if not coordinates[direction]:
                    continue
                coordinates[direction] -= 1
            elif operation != "translation":
                raise ValueError(operation)
            new_slots = tuple(sorted((*slots,flavour)))
            value = (-1)**(len(new_slots)-1-new_slots.index(flavour))
        new = ((*coordinates,new_slots),colour)
        if new in lookup:
            changes[i] = value, lookup[new]
        else:
            # A source at the boundary can only be used if its image exists.
            changes[i] = value, None
    return changes


def differentiate(poly, changes):
    # Multiply the image of each variable on the LEFT of its left superderivative.
    out = Counter()
    for (even,odd), c in poly.items():
        for i in set(even):
            if i not in changes:
                continue
            value,j = changes[i]
            if j is None:
                raise ValueError("The image exceeds the Cartan coordinate frame")
            if odd & (1 << j):
                continue
            k = even.index(i)
            sign = (-1)**((odd & ((1 << j)-1)).bit_count())
            out[even[:k]+even[k+1:], odd | (1 << j)] += c*even.count(i)*value*sign
        for i in bits(odd):
            if i not in changes:
                continue
            value,j = changes[i]
            if j is None:
                raise ValueError("The image exceeds the Cartan coordinate frame")
            sign = (-1)**((odd & ((1 << i)-1)).bit_count())
            out[tuple(sorted((*even,j))), odd ^ (1 << i)] += c*value*sign
    return {w:c for w,c in out.items() if c}


def verify_polynomial(poly, denominator, expected, variables):
    ordered = sorted((tuple(sorted((*even,*bits(odd)))), c) for (even,odd),c in poly.items())
    if not ordered or len(ordered) != expected["terms"]:
        raise ArithmeticError("The independent polynomial support differs")
    checksum = sha256()
    for word, c in ordered:
        checksum.update((json.dumps([word,str(fmpq(c,denominator))],separators=(",",":"))+"\n").encode())
    first, c = ordered[0]
    literal = [[[a,b,list(slots)],colour] for (a,b,slots),colour in (variables[i] for i in first)]
    if (checksum.hexdigest() != expected["sha256"] or str(fmpq(c,denominator)) != expected["coefficient"]
            or literal != expected["monomial"]):
        raise ArithmeticError("A rational Cartan coefficient or its monomial differs")
    return len(ordered)


def review(repository, data, path):
    native(repository)
    certificate = read(path)
    if any(digest(data/k) != v for k,v in certificate["input_sha256"].items()):
        raise ValueError("The archived inputs differ")
    seed = read(data/"su3-pure-dotted-primitive.json")
    diagonal = Diagonal(3,(5,5,3,3,3))
    variables = [(letter,colour) for letter in diagonal.basis for colour in range(2)]
    trace = {as_word(w):fmpq(c) for w,c in seed["trace"]}
    pure, denominator = packed_trace(diagonal,trace)
    checked = verify_polynomial(pure,denominator,certificate["pure"],variables)

    def apply(poly, direction, flavour, operation):
        return differentiate(poly,variable_images(variables,direction,flavour,operation))

    shears = [(d,f) for f in range(3) for d in range(2)]
    bottom, sizes = pure, []
    for d,f in shears:
        bottom = apply(bottom,d,f,"reverse")
        sizes.append(len(bottom))
    if sizes != certificate["reverse_shear_terms"]:
        raise ArithmeticError("An intermediate shear differs")
    checked += verify_polynomial(bottom,denominator,certificate["balanced"],variables)
    lifted = bottom
    for d,f in reversed(shears):
        lifted = apply(lifted,d,f,"forward")
    scale = fmpq(certificate["inverse_shear_coefficient"])
    if not scale or lifted != {w:c*scale for w,c in pure.items()}:
        raise ArithmeticError("The inverse shear coefficient differs")

    inventory = [tuple(r["flavours"]) for r in certificate["descendants"]]
    if inventory != [s for k in (1,2,3) for s in combinations(range(3),k)]:
        raise ValueError("The seven nonempty flavour subsets are required")
    swapped = 0
    for subset, row in zip(inventory,certificate["descendants"],strict=True):
        state = bottom
        # Reverse the application order independently, including its exterior sign.
        for f in reversed(subset):
            state = apply(state,0,f,"translation")
        sign = (-1)**(len(subset)*(len(subset)-1)//2)
        if sign < 0:
            state = {w:-c for w,c in state.items()}
            swapped += 1
        checked += verify_polynomial(state,denominator,row,variables)
    if [r["diagram"] for r in certificate["diagrams"]] != [[5,5,r] for r in (1,2,3)]:
        raise ValueError("Unexpected Taylor diagrams")
    for r,row in enumerate(certificate["diagrams"],1):
        counts = {str(24+2*r+k):comb(3,r)*comb(6,k) for k in range(7)}
        if (counts != row["by_level"] or row["minimum_level"] != 24+2*r
                or sum(counts.values()) != row["dimension"]
                or sum(h for j,h in counts.items() if int(j)<=30) != row["through_30"]):
            raise ArithmeticError("The rectangle character factorization differs")
    if branching((6,6,0,0,0)).get((6,6)) != 1:
        raise ArithmeticError("The pure first-order target is absent")
    return dict(certificate_sha256=digest(path), seed_trace_terms=len(trace),
                checked_rational_coefficients=checked, reversed_subsets_with_negative_sign=swapped,
                inverse_shear_coefficient=str(scale), permanent_dimensions=sum(r["dimension"] for r in certificate["diagrams"]),
                permanent_through_30=sum(r["through_30"] for r in certificate["diagrams"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--certificate",type=Path,required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = review(args.repository.resolve(),args.data,args.certificate)
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent odd-translation replay differs")
    print(result["checked_rational_coefficients"], result["permanent_dimensions"])
