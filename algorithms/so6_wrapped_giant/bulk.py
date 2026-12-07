"""Quantize the odd SO(6) half-BPS oscillator sector and predict its scalar pairings."""
import argparse
from collections import Counter
from itertools import permutations
import json
from math import factorial, prod
from pathlib import Path


def slater(occupation):
    terms = {}
    for order in permutations(range(len(occupation))):
        inversions = sum(i>j for k,i in enumerate(order) for j in order[k+1:])
        terms[tuple(occupation[i] for i in order)] = (-1)**inversions
    return terms


def prediction():
    # The oriented Cartan blocks have eigenvalues +ix and -ix.
    vacuum = (4,2,0)
    trace_powers = [(2,2,2,2),(2,2,4),(4,4),(2,6),(8,)]
    by_operator = []
    for powers in trace_powers:
        state = slater(tuple(v+1 for v in vacuum))
        for power in powers:
            new = Counter()
            for exponents, c in state.items():
                for axis in range(3):
                    dest = list(exponents)
                    dest[axis] += power
                    new[tuple(dest)] += 2*(-1)**(power//2)*c
            state = new
        leading = {key:c for key,c in state.items() if c and key[0]>key[1]>key[2]}
        expanded = Counter()
        for key,c in leading.items():
            expanded.update({m:c*sign for m,sign in slater(key).items()})
        if expanded!=Counter({m:c for m,c in state.items() if c}):
            raise ValueError("Incomplete Slater decomposition")
        by_operator.append(leading)
    occupations = sorted(set().union(*by_operator),reverse=True)
    amplitudes = [[row.get(key,0) for key in occupations] for row in by_operator]
    norm = [prod(factorial(i) for i in key)//prod(factorial(i) for i in vacuum) for key in occupations]
    gram = [[sum(a*b*h for a,b,h in zip(row,col,norm,strict=True)) for col in amplitudes] for row in amplitudes]
    return dict(group="SO(6)",scalar_weight=[0,0,11,0,0],trace_powers=trace_powers,
                occupations=occupations,amplitudes=amplitudes,slater_norms=norm,gram=gram,
                integer_relation=[1,-12,12,32,-48],dimension=len(occupations),
                descendant_weight=[1,1,9,1,1],descendant_cartan_multiplier=11*11*10)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=p.parse_args()
    raw=(json.dumps(prediction(),indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ValueError("The frozen brane prediction differs")
