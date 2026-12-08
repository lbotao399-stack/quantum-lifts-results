"""Check the native product matrices on injective integer Cartan evaluations."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import json
from pathlib import Path
from random import Random

from flint import fmpz_mat

from compressed_images import setup
from product_quotient import recipes_at


def wedge(left, right):
    result = Counter()
    for x, a in left.items():
        for y, b in right.items():
            if set(x).isdisjoint(y):
                sign = (-1)**sum(i > j for i in x for j in y)
                result[tuple(sorted(x+y))] += sign*a*b
    return {t:c for t,c in result.items() if c}


def integer_point(family, even):
    # The third positive diagonal entry is minus the sum of the first two.
    # Each negative partner reverses every even and odd letter.
    entries = []
    for colour in range(3):
        d = {letter:{(): (even[i][colour] if colour < 2 else -sum(even[i]))}
             for i,letter in enumerate((0,1,2,6))}
        for i in range(3):
            d[i+3] = ({(2*i+colour,):1} if colour < 2 else {(2*i,):-1,(2*i+1,):-1})
        entries.append(d)

    @cache
    def trace(word):
        total = Counter()
        if len(word) % 2 == 0:
            for d in entries:
                v = {():2}
                for letter in word:
                    v = wedge(v,d[letter])
                total.update(v)
        return total

    @cache
    def factor(i):
        value = Counter()
        for (paths,words), c in family[i]["expr"].items():
            if paths or len(words) != 1:
                raise ValueError("Expected a single closed trace")
            value.update({m:c*a for m,a in trace(words[0]).items()})
        return value

    @cache
    def evaluate(recipe):
        if not recipe:
            return {():1}
        return wedge(evaluate(recipe[:-1]),factor(recipe[-1]))
    return evaluate


def evaluations(witnesses, evaluators):
    table = []
    for terms in witnesses:
        row = Counter()
        for j,evaluate in enumerate(evaluators):
            for c, recipe in terms:
                row.update({(j,m):c*a for m,a in evaluate(tuple(recipe)).items()})
        table.append({key:value for key,value in row.items() if value})
    return table


def verify(repository, data, record):
    setup(repository)
    if (record["level"],record["source_group"],record["target_group"]) != (30,"Sp3","G2"):
        raise ValueError("Unexpected cohomology map")
    def read(name):
        return json.loads((data/name).read_bytes())
    first_source = {tuple(b["weight"]):b["products"]["witnesses"]
                    for b in read("first-spin-Sp3-image.json")["blocks"]}
    first_target = {tuple(p["weight"]):p["witnesses"] for p in read("first-spin-G2-restriction.json")["product_minors"]}
    cohomology = {(g["group"],tuple(b["weight"]),b["spin"]):b["cohomology"]
                  for g in read("level-coverage.json") for b in g["blocks"]}
    rng = Random(19630721)
    points = [[(rng.randrange(-7,8),rng.randrange(-7,8)) for _ in range(4)] for _ in range(12)]
    if [row["spin"] for row in record["rows"]] != [1,7]:
        raise ValueError("Expected complete first and seventh spin rows")
    checks = []
    for row in record["rows"]:
        spin = row["spin"]
        weights = [tuple(b["weight"]) for b in row["blocks"]]
        if len(set(weights)) != 27 or set(weights) != set(first_source):
            raise ValueError("Missing or repeated highest weight")
        total_source = total_target = total_kernel = checked_rows = 0
        for w,block in zip(weights,row["blocks"],strict=True):
            source = first_source[w] if spin == 1 else block.get("source_products",[])
            target = first_target.get(w,[]) if spin == 1 else block.get("target_products",[])
            ns,nt = len(source),len(target)
            if ((ns,nt,nt) != (block["source"],block["target"],block["rank"])
                    or (ns,nt) != tuple(cohomology[g,w,spin] for g in ("Sp3","G2"))):
                raise ArithmeticError("A product basis differs from its independently certified cohomology")
            family,allowed = recipes_at("G2",w,spin)
            if not {tuple(r) for terms in source+target for _,r in terms} <= set(allowed):
                raise ValueError("A product recipe has the wrong charge")
            values = evaluations(target+source,[integer_point(family,x) for x in points])
            keys = sorted(set().union(*values))
            target_values = fmpz_mat(nt,len(keys),[r.get(k,0) for r in values[:nt] for k in keys])
            if target_values.rank() != nt or len(block["matrix_rows"]) != ns:
                raise ArithmeticError("The independent integer points do not separate the target basis")
            for computed,coeffs in zip(values[nt:],block["matrix_rows"],strict=True):
                if len({j for j,_,_ in coeffs}) != len(coeffs) or any(not 0 <= j < nt for j,_,_ in coeffs):
                    raise ValueError("Invalid target coordinate")
                predicted = Counter()
                for j,n,d in coeffs:
                    predicted.update({k:Fraction(n,d)*v for k,v in values[j].items()})
                if computed != {k:v for k,v in predicted.items() if v}:
                    raise ArithmeticError("The claimed class has different integer evaluations")
            piv = block["preimage_rows"]
            if len(set(piv)) != nt or any(not 0 <= j < ns for j in piv):
                raise ValueError("Invalid source pivots")
            pivot_values = fmpz_mat(nt,len(keys),[values[nt+j].get(k,0) for j in piv for k in keys])
            if pivot_values.rank() != nt:
                raise ArithmeticError("The chosen native classes do not span the exceptional image")
            kernel = block["kernel"]
            linear = fmpz_mat(len(kernel),ns)
            for i,terms in enumerate(kernel):
                for j,c in terms:
                    if not 0 <= j < ns or linear[i,j]:
                        raise ValueError("Invalid kernel coordinate")
                    linear[i,j] = c
            all_values = fmpz_mat(ns,len(keys),[r.get(k,0) for r in values[nt:] for k in keys])
            if len(kernel) != ns-nt or linear.rank() != ns-nt or not (linear*all_values).is_zero():
                raise ArithmeticError("The integer kernel does not exhaust the nullspace")
            i,j,k = w
            dimension = (i-j+1)*(j-k+1)*(i-k+2)//2
            if dimension != block["flavour_dimension"]:
                raise ArithmeticError("Wrong flavour dimension")
            total_source += dimension*ns
            total_target += dimension*nt
            total_kernel += dimension*len(kernel)
            checked_rows += ns
        if (total_source,total_target,total_target,total_kernel) != tuple(row[k] for k in ("source","target","rank","kernel")):
            raise ArithmeticError("The independently reconstructed flavour totals differ")
        checks.append(dict(spin=spin,source_rows=checked_rows,source=total_source,target=total_target,kernel=total_kernel))
    return checks


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("record",type=Path)
    a = p.parse_args()
    print(json.dumps(verify(a.repository.resolve(),a.data,json.loads(a.record.read_bytes()))))
