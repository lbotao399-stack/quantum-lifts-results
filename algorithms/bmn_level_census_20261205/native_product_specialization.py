"""Specialize native symplectic products at the two spins with injective Cartan restriction."""
import argparse
from collections import Counter
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpq_mat, fmpz_mat

from cartan_kernel import coefficient_rows, pivots
from compressed_images import setup
from flavour_spectrum import flavour_weights
from highest_product_minor import run as highest_products
from level_coverage import coverage
from product_quotient import recipes_at
from two_flavours import PRIME


def evaluated_products(family, recipes, witnesses):
    used = sorted({tuple(r) for terms in witnesses for _,r in terms})
    if any(len(r) < 2 for r in used) or not set(used) <= set(recipes):
        raise ValueError("Invalid proper product for this weight and spin")
    pieces = dict(zip(used, coefficient_rows("G2", family, used), strict=True))
    rows = []
    for terms in witnesses:
        row = Counter()
        for coefficient, recipe in terms:
            for monomial, value in pieces[tuple(recipe)].items():
                row[monomial] += coefficient * value
        rows.append({m:v for m,v in row.items() if v})
    return rows


def coordinates(family, recipes, source, target):
    size = len(source)
    count = target["rank"]
    target_rows = target["witnesses"]
    columns = [tuple(m) for m in target["monomials"]]
    if len(columns) != len(set(columns)) or len(columns) != count or len(target_rows) != count:
        raise ValueError("The target basis and its coefficient columns differ in size")
    rows = evaluated_products(family, recipes, target_rows + source)
    all_columns = sorted(set().union(*rows))
    target_values = fmpz_mat(count,len(all_columns),[r.get(m,0) for r in rows[:count] for m in all_columns])
    source_values = fmpz_mat(size,len(all_columns),[r.get(m,0) for r in rows[count:] for m in all_columns])
    target_minor = fmpz_mat(count,count,[r.get(m,0) for r in rows[:count] for m in columns])
    if int(target_minor.det()) % PRIME != target["determinant"] or not target_minor.det():
        raise ArithmeticError("The exceptional integral basis determinant differs")
    selected = fmpz_mat(size,count,[r.get(m,0) for r in rows[count:] for m in columns])
    if count:
        matrix = fmpq_mat(target_minor).transpose().solve(fmpq_mat(selected).transpose()).transpose()
        indices = pivots(selected.transpose().tolist(), PRIME)
    else:
        matrix, indices = fmpq_mat(size,0), []
    if len(indices) != count or matrix*fmpq_mat(target_values) != fmpq_mat(source_values):
        raise ArithmeticError("Specialization does not reproduce every exceptional coefficient")
    preimages = fmpq_mat(count,count,[matrix[i,j] for i in indices for j in range(count)])
    if not preimages.det():
        raise ArithmeticError("The indicated rows do not map onto the target")
    quotient = matrix*preimages.inv() if count else matrix
    relations = []
    pivots_set = set(indices)
    for i in range(size):
        if i in pivots_set:
            continue
        scale = lcm(*(int(quotient[i,j].q) for j in range(count)))
        row = {i:scale}
        for j, anchor in enumerate(indices):
            if quotient[i,j]:
                row[anchor] = -int(scale*quotient[i,j])
        if gcd(*row.values()) != 1:
            raise ArithmeticError("Unreduced integral kernel vector")
        relations.append(sorted(row.items()))
    def sparse_row(i):
        return [[j,int(matrix[i,j].p),int(matrix[i,j].q)] for j in range(count) if matrix[i,j]]
    return dict(source=size,target=count,rank=count,coefficient_columns=len(all_columns),
                matrix_rows=[sparse_row(i) for i in range(size)],preimage_rows=indices,kernel=relations)


def calculate(repository, data):
    def load(name):
        return json.loads((data/name).read_bytes())
    setup(repository)
    sources = {tuple(b["weight"]):b["products"] for b in load("first-spin-Sp3-image.json")["blocks"]}
    targets = {tuple(p["weight"]):p for p in load("first-spin-G2-restriction.json")["product_minors"]}
    native = {}
    for group in ("Sp3","G2"):
        native[group] = {(tuple(b["weight"]),b["spin"]):b for b in coverage(repository,data,group)["blocks"]}
    exceptional = {r["spin"]:r for r in load("restriction-G2.json")["rows"]}
    empty = dict(rank=0,witnesses=[],monomials=[],determinant=1)
    results = []
    for spin in (1,7):
        maps = [load(f"restriction-Sp3-{spin}.json"),exceptional[spin]]
        if any((r["group"],r["level"],r["spin"],r["kernel"]) != (g,30,spin,0)
               for g,r in zip(("Sp3","G2"),maps,strict=True)):
            raise ValueError("Both native Cartan restriction maps must be injective")
        weights = sorted({w for w,s in native["Sp3"] if s == spin},reverse=True)
        if set(weights) != {w for w,s in native["G2"] if s == spin} or len(weights) != 27:
            raise ValueError("The native level-30 weight inventories differ")
        blocks = []
        for w in weights:
            packets = []
            for group, first in (("Sp3",sources),("G2",targets)):
                b = native[group][w,spin]
                if b["cohomology"] is None or b["proper_product_quotient"] != 0:
                    raise ValueError("A native product quotient is incomplete")
                if spin == 1:
                    p = first.get(w,empty)
                else:
                    p = highest_products(repository,group,w,spin,16) if b["cohomology"] else empty
                if p["rank"] != b["cohomology"] or len(p["witnesses"]) != p["rank"]:
                    raise ArithmeticError("Cartan-independent products do not span the native source")
                packets.append(p)
            left,right = packets
            family,recipes = recipes_at("Sp3",w,spin)
            block = coordinates(family,recipes,left["witnesses"],right)
            if spin == 7 and left["rank"]:
                block["source_products"] = left["witnesses"]
                block["target_products"] = right["witnesses"]
            blocks.append(dict(weight=w,flavour_dimension=sum(flavour_weights(w).values()),**block))
        totals = {k:sum(b[k]*b["flavour_dimension"] for b in blocks) for k in ("source","target","rank")}
        if (totals["source"],totals["target"],totals["rank"]) != (maps[0]["source"],maps[1]["source"],maps[1]["source"]):
            raise ArithmeticError("The highest-weight matrices do not exhaust the native cohomology")
        results.append(dict(spin=spin,**totals,kernel=totals["source"]-totals["rank"],blocks=blocks))
    return dict(level=30,source_group="Sp3",target_group="G2",rows=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out",type=Path)
    output.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(),args.data)
    raw = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.verify:
        if args.verify.read_bytes() != raw:
            raise ArithmeticError("The rational specialization matrices differ")
    else:
        args.out.write_bytes(raw)
    for r in result["rows"]:
        print(r["spin"],r["source"],r["rank"],r["kernel"])
