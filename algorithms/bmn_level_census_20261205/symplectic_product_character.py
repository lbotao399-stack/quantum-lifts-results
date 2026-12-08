"""Exact flavour character of the level-30 proper products on the symplectic Cartan."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import permutations
import json
from math import gcd
from pathlib import Path

from flint import nmod_mat

from cartan_kernel import coefficient_rows
from compressed_images import setup
from flavour_spectrum import flavour_weights
from product_quotient import recipes_at
from review_three import weight_multiplicity


def pack(monomial):
    mask, *powers = monomial
    if not 0 <= mask < 512 or len(powers) != 12 or not all(0 <= n <= 15 for n in powers):
        raise ValueError("Invalid level-30 symplectic Cartan monomial")
    return mask + sum(n << (9 + 4*i) for i,n in enumerate(powers))


@lru_cache(maxsize=131072)
def orbit_representative(word):
    # Rank is unchanged by retaining one coordinate from each signed-permutation orbit.
    colours = []
    for i in range(3):
        powers = tuple((word >> (9+4*(3*j+i))) & 15 for j in range(4))
        odd = tuple((word >> (3*j+i)) & 1 for j in range(3))
        if (sum(powers)+sum(odd)) % 2:
            raise ArithmeticError("A nonzero coefficient violates a single-colour sign reversal")
        colours.append(powers+odd)
    return colours[0] <= colours[1] <= colours[2]


def coefficient_matrix(family, recipes):
    rows = []
    for terms in coefficient_rows("Sp3", family, recipes):
        row = {word:c for monomial,c in terms.items() if orbit_representative(word := pack(monomial))}
        rows.append(row)
    return rows


def primitive(row, expression):
    divisor = gcd(*row.values(), *expression.values())
    if divisor > 1:
        for table in (row, expression):
            for key in table:
                table[key] //= divisor


def eliminate(table, basis, factor, multiple):
    result = {key:factor*value for key,value in table.items()}
    for key,value in basis.items():
        reduced = result.get(key,0) - multiple*value
        if reduced:
            result[key] = reduced
        else:
            result.pop(key,None)
    return result


def exact_rank(rows, save_relations=True):
    frequencies = Counter(w for r in rows for w in r)
    columns = sorted(frequencies,key=lambda w:(frequencies[w],w))
    order = {w:i for i,w in enumerate(columns)}
    basis = {}
    selected, relations = [], []
    for index in sorted(range(len(rows)),key=lambda i:(len(rows[i]),i)):
        row = {order[w]:c for w,c in rows[index].items()}
        expression = {index:1} if save_relations else {}
        while row:
            lead = min(row)
            if lead not in basis:
                basis[lead] = row, expression
                selected.append(index)
                break
            pivot, origins = basis[lead]
            divisor = gcd(pivot[lead],row[lead])
            factor, multiple = pivot[lead]//divisor, row[lead]//divisor
            row = eliminate(row,pivot,factor,multiple)
            expression = eliminate(expression,origins,factor,multiple)
            primitive(row, expression)
        else:
            if not save_relations:
                continue
            if expression[index] < 0:
                expression = {i:-v for i,v in expression.items()}
            relations.append([index,sorted(expression.items())])
    retained = [columns[i] for i in basis]
    square = [[rows[i].get(w,0) for w in retained] for i in selected]
    prime = 1000003
    det = int(nmod_mat(square,prime).det()) if selected else 1
    if not det:
        raise ArithmeticError("The selected rational minor is zero at the review prime")
    record = dict(recipes=len(rows),orbit_columns=len(columns),rank=len(selected),rows=selected,
                  columns=retained,prime=prime,determinant=det)
    if save_relations:
        record["relations"] = relations
    else:
        record["dependent_rows"] = len(rows)-len(selected)
    return record


def calculate(weight, spin):
    family, recipes = recipes_at("Sp3",weight,spin)
    return dict(weight=list(weight),spin=spin,**exact_rank(coefficient_matrix(family,recipes),spin==5))


def assemble(spin,blocks):
    weights = sorted((tuple(b["weight"]) for b in blocks),reverse=True)
    if weights != [(i,j,15-i-j) for i in range(15,4,-1) for j in range(min(i,15-i),-1,-1)
                   if 0 <= 15-i-j <= j]:
        raise ValueError("Expected the complete dominant level-30 weight list")
    ordinary = {tuple(b["weight"]):b["rank"] for b in blocks}
    highest = {}
    for weight in weights:
        contributions = sum(n*weight_multiplicity(w,weight) for w,n in highest.items())
        highest[weight] = ordinary[weight]-contributions
        if highest[weight] < 0:
            raise ArithmeticError("Negative flavour multiplicity")
    all_weights = {v:n for w,n in ordinary.items() for v in permutations(w)}
    total = sum(all_weights.values())
    rebuilt = Counter()
    for w,h in highest.items():
        for v,n in flavour_weights(w).items():
            rebuilt[v] += h*n
    if len(all_weights)!=136 or any(rebuilt[w]!=n for w,n in all_weights.items()):
        raise ArithmeticError("The interlacing character fails on an ordinary charge")
    return dict(group="Sp3",level=30,spin=spin,dimension=total,
                highest=[[list(w),n] for w,n in highest.items()],blocks=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--spin",type=int,choices=(3,5),required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    setup(args.repository.resolve())
    blocks = []
    for i in range(15,4,-1):
        for j in range(min(i,15-i),-1,-1):
            weight = i,j,15-i-j
            if not 0 <= weight[2] <= j:
                continue
            block = calculate(weight,args.spin)
            blocks.append(block)
            print(weight,block["recipes"],block["rank"],flush=True)
    record = assemble(args.spin,blocks)
    args.out.write_text(json.dumps(record,separators=(",",":"))+"\n")
    print(args.spin,record["dimension"],flush=True)
