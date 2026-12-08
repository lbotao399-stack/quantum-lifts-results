"""Count every SU(N) cochain adjacent to the incoming glueball equations at the given power."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"f4_complete_source_20261124"/"character_backend"))
from b2_schur_complex import centralizer, character, partitions


@cache
def end_trace(n, cycles):
    return sum(character(shape[::-1], cycles)**2 for shape in partitions(sum(cycles)) if len(shape) <= n)


@cache
def traceless_trace(n, cycles):
    counts = sorted(Counter(cycles).items())
    total = 0
    for multiplicities in product(*(range(m+1) for _,m in counts)):
        kept = tuple(d for (d,_), k in zip(counts,multiplicities) for _ in range(k))
        choices = prod(comb(m,k) for (_,m),k in zip(counts,multiplicities))
        total += (-1)**(len(cycles)-len(kept))*choices*end_trace(n,kept)
    return total


@cache
def multiplicity(n, content_type):
    value = Fraction()
    for cycle_sets in product(*(partitions(m) for m,_ in content_type)):
        sign = sum(m-len(c) for (m,odd),c in zip(content_type,cycle_sets) if odd)
        cycles = tuple(sorted(d for c in cycle_sets for d in c))
        value += Fraction((-1)**sign*traceless_trace(n,cycles),prod(centralizer(c) for c in cycle_sets))
    if value.denominator != 1 or value < 0:
        raise ArithmeticError("Invalid finite-colour invariant dimension")
    return int(value)


def letter_weight(letter):
    a,b,theta = letter
    return (a,b,*(int(j in theta) for j in range(3)))


UNITS = ((1,0,()),(0,1,()),(0,0,(0,)),(0,0,(1,)),(0,0,(2,)))


def compounds(size):
    for a in range(size+1):
        for b in range(size-a+1):
            for theta in combinations(range(3),size-a-b):
                yield (a,b,theta)


def profiles(mu, deficit):
    if deficit == 0:
        patterns = [()]
    elif deficit == 1:
        patterns = [(l,) for l in compounds(2)]
    elif deficit == 2:
        patterns = [(l,) for l in compounds(3)]
        patterns.extend(combinations_with_replacement(compounds(2),2))
    else:
        raise ValueError("The three adjacent lengths have deficits zero, one and two")
    for pattern in patterns:
        counts = list(mu)
        for l in pattern:
            counts = [m-s for m,s in zip(counts,letter_weight(l))]
        if min(counts)<0:
            continue
        full = tuple(sorted((*pattern,*(l for l,m in zip(UNITS,counts) for _ in range(m)))))
        yield full


def compute(n, power):
    if n < 3 or power < 1:
        raise ValueError("Supply SU(N) with N at least three and a positive glueball power")
    rows = []
    for order in range(power+1):
        weight = (power-order,power-order,order,order,order)
        for deficit in (2,1,0):
            contents = []
            for terms in profiles(weight,deficit):
                counts = sorted(Counter(terms).items())
                kind = tuple(sorted((m,len(l[2])%2==0) for l,m in counts))
                contents.append({"letters":counts,"dimension":multiplicity(n,kind)})
            rows.append({"order":order,"weight":weight,"length":sum(weight)-deficit,
                         "dimension":sum(s["dimension"] for s in contents),"contents":contents})
    return {"group":f"SU({n})","power":power,"maximum_incoming_order":power,"grades":rows}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--power",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=compute(args.colours,args.power)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    for i in range(args.power+1):
        print(i,[row["dimension"] for row in result["grades"] if row["order"]==i])
