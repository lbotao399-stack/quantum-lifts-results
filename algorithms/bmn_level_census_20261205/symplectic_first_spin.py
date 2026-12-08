"""Compute and independently replay the level-30 Sp(3) spin-one Cartan image."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from flint import nmod_mat

from cartan_character import calculate as cartan_character
from compressed_images import setup
from flavour_spectrum import flavour_weights
from highest_product_minor import run as product_minor
from level_coverage import coverage
from product_quotient import expand_recipe, recipes_at
from review_three import weight_multiplicity


def orbit_counts():
    """Fix the colour of the single fermion and order the two unmarked colours."""
    triples = [[(i, j, degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
               for degree in range(14)]
    ordinary = Counter()
    for marked_degree in range(1, 14, 2):
        for second_degree in range(0, 14-marked_degree, 2):
            third_degree = 13-marked_degree-second_degree
            for marked, second, third in product(triples[marked_degree], triples[second_degree],
                                                  triples[third_degree]):
                if second > third:
                    continue
                for species in range(3):
                    w = tuple(marked[i]+second[i]+third[i]+int(i != species) for i in range(3))
                    ordinary[w] += 1
    return ordinary


def native_dimensions(repository, data):
    return {tuple(b["weight"]): b["cohomology"] for b in coverage(repository, data, "Sp3")["blocks"]
            if b["spin"] == 1}


def assemble(blocks):
    target = sum(b["target"]*b["flavour_dimension"] for b in blocks)
    rank = sum(b["products"]["rank"]*b["flavour_dimension"] for b in blocks)
    return dict(group="Sp3", level=30, spin=1, target=target, rank=rank, cokernel=target-rank, blocks=blocks)


def calculate(repository, data):
    native = native_dimensions(repository, data)
    target = next(r for r in cartan_character("Sp3")["rows"] if r["spin"] == 1)
    ambient = dict(target["highest"])
    blocks = []
    for weight, h in sorted(native.items(), reverse=True):
        dim = ambient.get(weight, 0)
        packet = product_minor(repository, "Sp3", weight, 1, 16)
        rank = packet["rank"]
        if rank > dim or (h is not None and rank > h):
            raise ArithmeticError(("The product minor exceeds a dimension", weight))
        if rank < dim and rank != h:
            raise ArithmeticError(("The image has no matching upper bound", weight))
        block = dict(weight=list(weight), flavour_dimension=sum(flavour_weights(weight).values()),
                     target=dim, products=packet)
        if rank < dim:
            block["source_upper"] = h
        blocks.append(block)
    result = assemble(blocks)
    if result["target"] != target["dimension"]:
        raise ArithmeticError("The Cartan multiplicities do not reassemble")
    return result


@lru_cache(maxsize=512)
def diagonal_terms(traces):
    """Expand each defining trace on its three signed pairs of diagonal entries."""
    if any(len(t) % 2 for t in traces):
        return {}
    terms = Counter()
    for colours in product(range(3), repeat=len(traces)):
        powers = [0]*12
        odd = []
        for trace, colour in zip(traces, colours):
            for letter in trace:
                if letter < 3:
                    powers[3*letter+colour] += 1
                elif letter < 6:
                    odd.append(3*(letter-3)+colour)
                else:
                    raise ValueError("A field-strength letter cannot occur at spin one")
        if len(odd) != 1:
            raise ValueError("Expected one matter fermion")
        terms[(1 << odd[0], *powers)] += 2**len(traces)
    return terms


def review_products(weight, packet):
    from fortuity.bmn.words import Q_expr, charges_of_content, content
    from hw_extremal import action
    from protected import graph_expr

    family, recipes = recipes_at("Sp3", weight, 1)
    allowed = set(map(tuple, recipes))
    columns = [tuple(m) for m in packet["monomials"]]
    rank = packet["rank"]
    if ((packet["group"], tuple(packet["weight"]), packet["spin"], packet["prime"]) != ("Sp3", weight, 1, 1000003)
            or not len(columns) == len(set(columns)) == len(packet["witnesses"]) == rank):
        raise ValueError("The product minor has the wrong charge, modulus or shape")
    rows, sizes = [], []
    for witness in packet["witnesses"]:
        literal = Counter()
        for c, raw in witness:
            recipe = tuple(raw)
            if recipe not in allowed or not isinstance(c, int) or c == 0 or len(recipe) < 2:
                raise ValueError("A coefficient or proper-product recipe is invalid")
            for word, value in expand_recipe(family, recipe).items():
                literal[word] += c*value
        literal = {w: v for w, v in literal.items() if v}
        if not literal or any(charges_of_content(content(w)) != (1, *weight) for w in literal):
            raise ArithmeticError("A product is outside its native charge")
        graph = {((), w): v for w, v in literal.items()}
        if graph_expr(Q_expr(literal)) or any(action(graph, i, i+1) for i in (0, 1)):
            raise ArithmeticError("A product fails closure or a highest-weight equation")
        coefficients = Counter()
        for traces, v in literal.items():
            for m, n in diagonal_terms(traces).items():
                coefficients[m] += v*n
        rows.append([coefficients[m] % packet["prime"] for m in columns])
        sizes.append(len(literal))
    determinant = int(nmod_mat(rows, packet["prime"]).det()) if rank else 1
    if not determinant or determinant != packet["determinant"] or sizes != packet["literal_trace_words"]:
        raise ArithmeticError(("The literal diagonal coefficient minor differs", weight))


def review(repository, data, record):
    setup(repository)
    native = native_dimensions(repository, data)
    blocks = record["blocks"]
    if [tuple(b["weight"]) for b in blocks] != sorted(native, reverse=True) or len(native) != 27:
        raise ValueError("A flavour highest weight is missing or repeated")
    counts = orbit_counts()
    ordinary = [(i, j, 15-i-j) for i in range(16) for j in range(16-i)]
    rebuilt = Counter()
    for b in blocks:
        w = tuple(b["weight"])
        review_products(w, b["products"])
        rank, dim = b["products"]["rank"], b["target"]
        if not 0 <= rank <= dim or (native[w] is not None and rank > native[w]):
            raise ArithmeticError("The restriction rank exceeds a dimension")
        if rank < dim and (b.get("source_upper") != rank or native[w] != rank):
            raise ArithmeticError("The native upper bound is missing")
        if rank == dim and "source_upper" in b:
            raise ValueError("Unexpected source bound on a surjective block")
        multiplicities = [weight_multiplicity(w, v) for v in ordinary]
        if sum(multiplicities) != b["flavour_dimension"]:
            raise ArithmeticError("The Weyl dimension differs")
        rebuilt.update({v: dim*m for v, m in zip(ordinary, multiplicities)})
    if rebuilt != counts or record != assemble(blocks):
        raise ArithmeticError("Signed-colour orbit counts or restriction totals differ")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    out = parser.add_mutually_exclusive_group(required=True)
    out.add_argument("--out", type=Path)
    out.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        result = json.loads(args.verify.read_bytes())
    else:
        result = calculate(args.repository.resolve(), args.data)
    review(args.repository.resolve(), args.data, result)
    if args.out:
        args.out.write_text(json.dumps(result, separators=(",", ":"))+"\n")
    print(result["target"], result["rank"], result["cokernel"])
