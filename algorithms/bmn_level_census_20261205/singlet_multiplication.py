"""Reconstruct the G2 singlet multiplication from level 22 and its level-30 cokernel."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb, gcd, lcm, prod
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from cartan_kernel import coefficient_rows
from compressed_images import setup
from modular_minors import determinant
from product_quotient import expand_recipe, recipes_at
from shared_trace_evaluation import evaluate
from singlet_images import expand_sources


def add(total, row, coefficient=1):
    for word, value in row.items():
        total[word] += coefficient * value


def nonzero(row):
    return {word: value for word, value in row.items() if value}


def trace_words(row):
    if any(paths for paths, _ in row):
        raise ValueError("An open colour path entered a trace product")
    return {traces: value for (_, traces), value in row.items()}


def multiply(left, right):
    from fortuity.bmn.words import mul_expr
    from protected import graph_expr
    return graph_expr(mul_expr(trace_words(left), trace_words(right)))


def primitive(row):
    denominator = lcm(*(Fraction(value).denominator for value in row.values()))
    integers = {word: int(value * denominator) for word, value in row.items()}
    divisor = gcd(*integers.values())
    scale = Fraction(denominator, divisor)
    return {w: c // divisor for w, c in integers.items()}, [scale.numerator, scale.denominator]


def independent(rows):
    basis, chosen = {}, []
    for i, row in enumerate(rows):
        residual = {word: Fraction(c) for word, c in row.items()}
        while residual:
            word = min(residual)
            value = residual[word]
            if word not in basis:
                basis[word] = {w: c / value for w, c in residual.items()}
                chosen.append(i)
                break
            for w, c in basis[word].items():
                v = residual.get(w, 0) - value*c
                if v:
                    residual[w] = v
                else:
                    residual.pop(w, None)
    return chosen


def cartan_singlets():
    """Unsigned weight counts of the rank-two Cartan fields, before the colour Weyl quotient."""
    rho = (2, 1, 0)
    rows = []
    for fermions, strengths in ((5,0), (3,1), (1,2)):
        weights = []
        for order in permutations(rho):
            w = tuple(5+r-o for r,o in zip(rho, order))
            count = 0
            for f in product(range(3), repeat=3):
                if sum(f) != fermions:
                    continue
                scalars = [x-strengths-fermions+n for x,n in zip(w,f)]
                if min(scalars) >= 0:
                    count += (strengths+1)*prod(s+1 for s in scalars)*prod(comb(2,n) for n in f)
            sign = (-1)**sum(i < j for i, j in combinations(order, 2))
            weights.append(sign*count)
        if sum(weights):
            raise ArithmeticError("A Cartan singlet survives the flavour character subtraction")
        rows.append(dict(fermions=fermions, strengths=strengths, signed_weights=weights, singlets=sum(weights)))
    return rows


def fifth_trace(family):
    from fortuity.bmn.words import T_v
    from protected import graph_expr
    native = {(i,j): next(g["expr"] for g in family if g["name"]==("v",2,(i,),j))
              for i,j in product(range(3), repeat=2)}
    original = {(i,j): graph_expr(T_v((i,),j)) for i,j in native}

    def trace_fifth(matrix):
        result = Counter()
        for indices in product(range(3), repeat=5):
            term = {((), ()): 1}
            for i,j in zip(indices, indices[1:]+indices[:1]):
                term = multiply(term, matrix[i,j])
            add(result, term)
        return nonzero(result)

    value = trace_fifth(native)
    if not value or value != {w: 3**5*c for w,c in trace_fifth(original).items()}:
        raise ArithmeticError("The traceless fifth power differs from the direct colour trace expansion")
    return value


def targets(family, recipes, relations):
    from fortuity.bmn.words import Q_expr
    from hw_extremal import action, project
    from protected import graph_expr
    factors = [next(g["expr"] for g in family if g["name"]==("w",2,(i,))) for i in range(3)]
    sources, images = [], []
    for number, recipe in enumerate(recipes):
        source = {((), w): c for w,c in expand_recipe(family, recipe).items()}
        highest = project(source, (3,4,4,3))
        middle = action(highest, 2, 1)
        target = Counter()
        for c, term, factor in ((1,action(middle,1,0),factors[0]),(-1,middle,factors[1]),(1,highest,factors[2])):
            add(target, multiply(term, factor), c)
        target = nonzero(target)
        direct = project(multiply(source, factors[2]), (5,5,5,5))
        if target != {w: 3*c for w,c in direct.items()}:
            raise ArithmeticError(("Direct singlet projection and flavour contraction differ", number))
        sources.append(highest)
        images.append(target)
    kernels = []
    for relation in relations:
        row = Counter()
        for i, c in relation["terms"]:
            add(row, images[i], c)
        kernels.append(nonzero(row))
    basis = {"source": independent(sources), "full_image": independent(images), "kernel_image": independent(kernels)}
    chosen = [(kind,i,rows[i]) for kind,rows in (("kernel_image",kernels),("full_image",images))
              for i in basis[kind]]
    chosen.append(("trace_v2_fifth",0,fifth_trace(family)))
    evaluations, witnesses = [], []
    for number,(kind,i,row) in enumerate(chosen):
        if any(action(row,a,b) for a,b in ((0,1),(1,0),(1,2),(2,1))) or graph_expr(Q_expr(trace_words(row))):
            raise ArithmeticError(("A proposed singlet fails invariance or closure",kind,i))
        integer, scale = primitive(row)
        coefficients, = coefficient_rows("G2",[{"expr": integer}],[(0,)])
        if coefficients:
            raise ArithmeticError(("A product has a nonzero Cartan coefficient",kind,i))
        witnesses.append(dict(family=kind, index=i, integer_multiplier=scale, trace_words=len(integer)))
        evaluations.append((number, None, trace_words(integer)))
    return basis, witnesses, evaluations


def calculate(repository, libraries, data):
    classes = setup(repository)
    with ZipFile(data/"level22-restriction.zip") as z:
        products = json.loads(z.read("4-4-3/3-products.json"))
        kernel = json.loads(z.read("4-4-3/3-kernel.json"))
        spectrum = json.loads(z.read("spectrum.json"))
    family, allowed = recipes_at("G2",(4,4,3),3)
    recipes = products["recipes"]
    if not set(map(tuple, recipes)) <= set(allowed) or len(recipes)!=products["product_rank_lower"]:
        raise ValueError("Invalid ordinary source basis")
    three, = (r for r in spectrum["character"] if r["spin"]==3)
    _, domain, restricted = next(entry for entry in three["highest"] if entry[0]==[4,4,3])
    coefficients = list(coefficient_rows("G2",family,recipes))
    for rel in kernel["relations"]:
        residual = Counter()
        for i,c in rel["terms"]:
            add(residual, coefficients[i], c)
        if any(residual.values()):
            raise ArithmeticError("The proposed level-22 source relation survives Cartan restriction")
    if len(recipes)-len(kernel["relations"]) != kernel["cartan_rank"]:
        raise ArithmeticError("The source Cartan kernel is incomplete")

    basis, witnesses, rows = targets(family,recipes,kernel["relations"])
    with ZipFile(data/"spin-six.zip") as z:
        packet, review = [json.loads(z.read("G2/5-5-5/"+n+".json")) for n in ("boundary","review")]
    with ZipFile(data/"G2.zip") as z:
        chars = json.loads(z.read("characters.json"))
    col, = (r for r in chars["columns"] if r["weight"]==[5,5,5])
    count = len(packet["witnesses"])
    if count != col["blocks"][6]["dimension"]-review["incoming"] or count != review["outgoing_lower"]:
        raise ArithmeticError("The incoming rank is incomplete")
    table, width, prime = packet["probes"], packet["width"], packet["prime"]
    if (packet["group"],packet["highest_weight"],packet["level"],packet["spin"],prime)!=("G2",[5,5,5],30,6,251):
        raise ValueError("Wrong native boundary packet")
    boundary, nb, _ = evaluate("G2", prime, width, expand_sources(packet["witnesses"],6), table, classes, libraries, True)
    if sha256(boundary.astype("<u2",copy=False).tobytes()).hexdigest()!=packet["evaluation_sha256"]:
        raise ArithmeticError("Integral re-evaluation of the complete incoming frame differs")
    values, nv, _ = evaluate("G2", prime, width, rows, table, classes, libraries, True)
    # Keep all independent incoming rows. All three minors are in this one native frame.
    labels = [(r["family"],r["index"]) for r in witnesses]
    selected = [labels.index(x) for x in (("kernel_image",2),("kernel_image",4),("full_image",3),("trace_v2_fifth",0))]
    columns = list(packet["evaluation_columns"])
    used = set(columns)
    extras = [j for j in range(width) if j not in used][:4]
    if len(extras)!=4 or determinant(boundary[:,columns], prime)!=review["determinant"]:
        raise ArithmeticError("The independently reconstructed boundary minor differs")
    minors = []
    for n in (2,3,4):
        square = np.vstack((boundary,values[selected[:n]]))[:,columns+extras[:n]]
        det = determinant(square, prime)
        if not det:
            raise ArithmeticError(("The proposed product rank is uncertified",n))
        minors.append(dict(order=count+n, determinant=det))
    if (domain,restricted,len(basis["source"]),len(basis["full_image"]),len(basis["kernel_image"]))!=(4,3,4,3,2):
        raise ArithmeticError("Literal span dimensions and source character disagree")
    with (repository/"data/N4_G2_BMN_j30_555_classical_20261118.csv").open() as file:
        target, = (r for r in csv.DictReader(file) if int(r["spin"])==5)
    target_dimension = int(target["dimension"])-count-int(target["outgoing_rank"])
    if target_dimension != len(selected) or count!=int(target["incoming_rank"]):
        raise ArithmeticError("The four product classes do not exhaust the native target")
    return dict(group="G2",source_level=22,source_weight=[4,4,3],source_spin=3,
                target_level=30,target_weight=[5,5,5],target_spin=5,source_ordinary_recipes=len(recipes),
                source_ordinary_relations=len(kernel["relations"]),domain=domain,restricted_domain=restricted,
                cartan_character=cartan_singlets(),literal_bases=basis,witnesses=witnesses,
                boundary_rank=count,boundary_determinant=review["determinant"],prime=prime,
                selected_product_rows=selected,added_columns=extras,minors=minors,
                restricted_image_rank=2,image_rank=3,cokernel=target_dimension-3,
                boundary_trace_values=nb,product_trace_values=nv)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("repository","libraries","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    args=parser.parse_args()
    report=calculate(args.repository.resolve(),args.libraries.resolve(),args.data.resolve())
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["minors"])
