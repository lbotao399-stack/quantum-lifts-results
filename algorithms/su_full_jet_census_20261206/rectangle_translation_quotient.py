"""Separate all exterior descendants of the SU(3) rectangle modulo dotted translations."""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

from flint import fmpz_mat

from degree_ten_census import digest, read
from schur_characters import branching, horizontal, partitions


def wedge_front(i, labels):
    if i in labels:
        return 0, labels
    return (-1)**sum(j<i for j in labels), tuple(sorted((i,*labels)))


def replace(labels, position, value):
    rest = labels[:position]+labels[position+1:]
    sign, target = wedge_front(value,rest)
    return (-1)**position*sign, target


def flavour(row, column, external, seed):
    result = Counter()
    for h,i in enumerate(external):
        if i == column:
            sign,other = replace(external,h,row)
            result[other,seed] += sign
    for h,i in enumerate(seed):
        if i%3 == column:
            sign,other = replace(seed,h,3*(i//3)+row)
            result[external,other] += sign
    return {w:v for w,v in result.items() if v}


@cache
def lower(i, external, seed):
    if not external:
        return {}
    first, tail = external[0], external[1:]
    out = Counter({(tail,seed):len(tail)+len(seed) if first == i else 0})
    out.subtract(flavour(first,i,tail,seed))
    for (middle,parent), c in lower(i,tail,seed).items():
        sign,other = wedge_front(first,middle)
        out[other,parent] -= sign*c
    return {w:v for w,v in out.items() if v}


def contraction_minor(r,t):
    basis = list(product(combinations(range(3),r),combinations(range(6),t)))
    index = {v:i for i,v in enumerate(basis)}
    matrix = fmpz_mat(len(basis),len(basis))
    for column,(ext,seed) in enumerate(basis):
        direct = Counter()
        for i in range(3):
            for (middle,parent),c in lower(i,ext,seed).items():
                sign,other = wedge_front(i,middle)
                direct[other,parent] += sign*c
        # Exchange a flavour on an external slot with one on a seed slot.
        swaps = Counter({(ext,seed):r*(t+r-1)})
        for h,j in enumerate(ext):
            for k,label in enumerate(seed):
                axis,i = divmod(label,3)
                s,new_ext = replace(ext,h,i)
                u,new_seed = replace(seed,k,3*axis+j)
                swaps[new_ext,new_seed] -= s*u
        if swaps != direct:
            raise ArithmeticError("The contraction recurrence differs from flavour exchange")
        for word,c in direct.items():
            if c:
                matrix[index[word],column] = c
    determinant = int(matrix.det())
    if matrix != matrix.transpose() or determinant <= 0:
        raise ArithmeticError("A lowering minor is singular or has incorrect symmetry")
    return dict(exterior_translations=r, seed_theta_slots=t, order=len(basis), determinant=str(determinant))


def calculate(data):
    names = ("su3-odd-translation-rectangle.json","su3-odd-translation-rectangle-review.json",
             "su3-pure-dotted-primitive.json","su3-degree11-pure.json",
             "su3-dressing-characters.json","su-translation-ward.json")
    odd,review,seed,eleven,dressing,ward = [read(data/k) for k in names]
    pins = {k:digest(data/k) for k in names}
    if (review["certificate_sha256"] != pins[names[0]]
            or any(odd["input_sha256"][names[k]] != pins[names[k]] for k in (2,4,5))
            or odd["length"] != 7 or odd["inverse_shear_coefficient"] != "7200"
            or not odd["native_checks"]["exterior_dotted_commutators"]
            or not odd["native_checks"]["exterior_anticommutators"]
            or ward["native_checks"]["translation_commutators"] <= 0):
        raise ValueError("The three-colour source or translation identities differ")
    first = {tuple(r["diagram"]):r for r in eleven["diagrams"]}
    if (first[(6,5)]["by_length"]["7"] != {"products":0,"translated_seed":1}
            or {tuple(r["dotted"]) for r in eleven["translations"] if r["cartan_terms"]} != {(6,5),(5,6)}):
        raise ValueError("The pure dotted first derivative was not detected")
    nine,ten = dressing["degrees"]
    if (any(row["lengths"].get("7") for row in nine["outside_products"])
            or [(r["diagram"],r["lengths"]["7"]) for r in ten["outside_products"] if "7" in r["lengths"]]
            != [([5,5],1)]):
        raise ArithmeticError("Another undressed parent enters the first translation space")
    shapes = [s for s in partitions(11) if horizontal((5,5),s)]
    if shapes != [(6,5),(5,5,1)]:
        raise ArithmeticError("The first translation tensor product has a different decomposition")
    words = Counter()
    for n in range(7):
        for subset in combinations(range(6),n):
            weight = [5,5,0,0,0]
            for k in subset:
                axis,f = divmod(k,3)
                weight[axis] -= 1
                weight[2+f] += 1
            words[tuple(weight)] += 1
    for w,m in words.items():
        if branching(w).get((5,5),0) != m:
            raise ArithmeticError("The six exterior shears have the wrong character")
    first_weights = Counter()
    for w,m in words.items():
        for i in range(5):
            target = list(w)
            target[i] += 1
            first_weights[tuple(target)] += m
    for w,m in first_weights.items():
        if sum(branching(w).get(s,0) for s in shapes) != m:
            raise ArithmeticError("The two Pieri summands have the wrong total weight")
    minors = [contraction_minor(r,t) for r in (2,3) for t in range(7)]
    joint = Counter({int(j):v for j,v in seed["diagram_dimensions_by_level"].items()})
    for r,row in enumerate(odd["diagrams"],1):
        if (row["diagram"] != [5,5,r] or row["dimension"] != 64*comb(3,r)
                or r > 1 and sum(b["order"] for b in minors if b["exterior_translations"]==r) != row["dimension"]):
            raise ArithmeticError("The contracted sectors do not exhaust the Taylor diagram")
        joint.update({int(j):v for j,v in row["by_level"].items()})
    if joint != Counter({j:sum(comb(6,k)*comb(3,r) for k in range(7) for r in range(4)
                                if j==24+k+2*r) for j in range(24,37)}):
        raise ArithmeticError("The homogeneous quotient character differs")
    translated = {j:sum(v*(1+(j-k)//3) for k,v in joint.items() if j>=k and (j-k)%3==0)
                  for j in joint}
    return dict(colours=3, length=7, input_sha256=pins, first_translation_dimension=sum(first_weights.values()),
                first_dotted_dimension=2*sum(words.values()), lowering_minors=minors,
                quotient_by_level=dict(sorted(joint.items())), quotient_total=joint.total(),
                quotient_through_30=sum(v for j,v in joint.items() if j<=30),
                classical_dotted_span_by_level_through_36=dict(sorted(translated.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = calculate(args.data)
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The exterior-translation quotient receipt differs")
    print(result["quotient_total"],result["quotient_through_30"])
