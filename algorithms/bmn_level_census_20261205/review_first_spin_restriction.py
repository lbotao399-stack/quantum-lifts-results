"""Check the Cartan cokernel using signed Weyl matrices and literal integral trace products."""
import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path

from flint import fmpz_mpoly_ctx, nmod_mat

from cartan_kernel import coefficient_rows
from compressed_images import setup
from highest_product_minor import certify
from level_coverage import coverage
from product_quotient import expand_recipe, recipes_at


def weyl_matrices():
    coordinates = ((1,0), (0,1), (-1,-1))
    return {tuple(tuple(sign*x for x in coordinates[i]) for i in order[:2])
            for order in permutations(range(3)) for sign in (-1, 1)}


def symmetric_trace(matrix):
    (a,b),(c,d) = matrix
    trace, det = a+d, a*d-b*c
    denominator = [1]
    for _ in range(3):
        out = [0]*(len(denominator)+2)
        for j,v in enumerate(denominator):
            out[j] += v
            out[j+1] -= trace*v
            out[j+2] += det*v
        denominator = out
    coefficients = [1]
    for n in range(1,14):
        coefficients.append(-sum(denominator[j]*coefficients[n-j]
                                 for j in range(1, min(n,len(denominator)-1)+1)))
    return 3*trace*coefficients[13]


def orbit_rows(matrices):
    ring = fmpz_mpoly_ctx.get(tuple(f"{letter}{i}" for letter in "XYZF" for i in range(2)))
    xs = ring.gens()
    answers = []
    for slot in (0,1):
        coeffs = [ring.constant(0) for _ in range(6)]
        for matrix in matrices:
            (a,b),(c,d) = matrix
            x = (c*xs[0]+d*xs[1])**12
            for species in range(3):
                term = x*(a*xs[2*species]+b*xs[2*species+1])
                for odd,v in enumerate(matrix[slot]):
                    coeffs[2*species+odd] += v*term
        answers.append({(1<<i,*map(int,m)):int(c) for i,p in enumerate(coeffs) for m,c in p.to_dict().items()})
    return answers


def review(repository, data, packet):
    setup(repository)
    matrices = weyl_matrices()
    if len(matrices) != 12 or sum(map(symmetric_trace, matrices)) != len(matrices)*packet["cartan_dimension"]:
        raise ArithmeticError("The unrefined Weyl dimension differs")
    actual, rows = {}, []
    for record in packet["product_minors"]:
        w = tuple(record["weight"])
        family, admissible = recipes_at("G2", w, 1)
        allowed = set(map(tuple, admissible))
        if w in actual or any(tuple(r) not in allowed for row in record["witnesses"] for _,r in row):
            raise ValueError("Invalid product family")
        if json.loads(json.dumps(certify("G2", family, record["witnesses"], w, 1))) != record:
            raise ArithmeticError("A highest-weight product minor differs")
        actual[w] = record["rank"]
        if w == (13,1,1):
            for terms in record["witnesses"]:
                total = Counter()
                for c, recipe in terms:
                    for word, v in expand_recipe(family, tuple(recipe)).items():
                        total[((),word)] += c*v
                row, = coefficient_rows("G2", [{"expr": {w:c for w,c in total.items() if c}}], [(0,)])
                rows.append(row)
    weights = {tuple(r["weight"]):r for r in packet["weights"]}
    if len(weights) != 27 or not actual.keys() <= weights.keys() or any(r["image"] != actual.get(w,0) for w,r in weights.items()):
        raise ArithmeticError("The product multiplicities disagree")
    dimensions = [((i-j+1)*(j-k+1)*(i-k+2)//2, r) for (i,j,k),r in weights.items()]
    native = {tuple(b["weight"]):b["cohomology"] for b in coverage(repository, data, "G2")["blocks"]
              if b["spin"] == 1}
    if (any(n != r["dimension"] for n,r in dimensions)
            or {w:r["image"] for w,r in weights.items()} != native
            or sum(n*native[tuple(r["weight"])] for n,r in dimensions) != packet["cohomology_dimension"]
            or sum(n*r["cartan"] for n,r in dimensions) != packet["cartan_dimension"]
            or sum(n*r["image"] for n,r in dimensions) != packet["image_dimension"]
            or packet["cartan_dimension"]-packet["image_dimension"] != packet["cokernel_dimension"]):
        raise ArithmeticError("The flavour dimensions do not add up")
    rows.extend(orbit_rows(matrices))
    witness = packet["cokernel_minor"]
    columns = [tuple(c) for c in witness["columns"]]
    if len(rows) != len(set(columns)) or len(rows) != 9 or witness["prime"] != 1000003:
        raise ValueError("Expected nine independent coefficient columns")
    det = int(nmod_mat([[row.get(m,0) for m in columns] for row in rows],1000003).det())
    if det == 0 or det != witness["determinant"]:
        raise ArithmeticError("The two independent Weyl sums fail the coefficient determinant")
    return len(actual), det


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("packet", type=Path)
    a = p.parse_args()
    print(review(a.repository.resolve(), a.data, json.loads(a.packet.read_bytes())))
