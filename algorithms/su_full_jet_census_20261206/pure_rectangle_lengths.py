"""Match all pure (6,6) cohomology upper bounds to rational diagonal restrictions."""
import argparse
from collections import defaultdict
from functools import cache
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat

from cartan_dressings import Diagonal, multiply
from degree_ten_census import digest, read
from low_levels import derivative, native
from pure_dotted_stable import product_character
from review_rotation_minors import checked_minor
from rotation_minors import native_inputs, seed_for


def product_ranks(su, weight, colours=4):
    a, b = weight
    diagonal = Diagonal(colours, (a, b, 0, 0, 0))
    generators = [(i, j) for i in range(1, a + 1) for j in range(1, b + 1)]
    sign, word = su.canonical_multi((((1, 0, ()), (0, 1, ())),))

    @cache
    def translated(i, j):
        if i > 1:
            return derivative(su, translated(i - 1, j), 0)
        if j > 1:
            return derivative(su, translated(i, j - 1), 1)
        return {word: sign}

    restrictions = []
    for i, j in generators:
        trace = translated(i, j)
        if any(su.differential(trace).values()):
            raise ArithmeticError(("A translated trace is not closed", i, j))
        restrictions.append(diagonal.expression(trace))
    columns = defaultdict(list)

    def extend(i, j, first, length, value):
        if i == j == 0:
            columns[length].append(value)
            return
        for k in range(first, len(generators)):
            u, v = generators[k]
            if u <= i and v <= j:
                extend(i - u, j - v, k, length + 2, multiply(value, restrictions[k]))

    extend(a, b, 0, 0, {(0, 0): 1})
    diagonal.trace.cache_clear()
    diagonal.word.cache_clear()
    # In rational exterior-monomial coordinates, the Gram matrix has exactly
    # the kernel of the column matrix, by positivity after embedding in R.
    expected = product_character(a, b)
    result = {}
    for y, vectors in sorted(columns.items()):
        if len(vectors) != expected[a, b, y]:
            raise ArithmeticError("The independent product enumeration differs")
        gram = fmpz_mat([[sum(c * right.get(k, 0) for k, c in left.items())
                          for right in vectors] for left in vectors])
        result[y] = dict(products=len(vectors), diagonal_rank=gram.rank())
    return result


def calculate(repository, data):
    scan_path = data / "su4-pure-dotted-index-scan.json"
    family_path = data / "nine-letter-classification.json"
    archive_path = data / "su4-pure-first-ten.zip"
    terminal_path = data / "su4-pure-terminal.json"
    survival_path = data / "nine-letter-survival.json"
    scan, family = read(scan_path), read(family_path)
    survival = read(survival_path)
    if (scan["colours"] != 4 or scan["selected"] != [6, 6] or family["colours"]["4"]["primitive"] != 1
            or survival["input_sha256"][family_path.name] != digest(family_path)):
        raise ValueError("The selected four-colour weight or primitive differs")
    su = native(repository)
    weights = ((6, 6), (7, 5))
    products = {w: product_ranks(su, w) for w in weights}
    counted = {tuple(r["dotted"]): r["length_dimensions"] for r in scan["charges"]}
    dimensions = [sum(x[:2]) - sum(z[:2]) for x, z in zip(*(counted[w] for w in weights), strict=True)] + [0]
    rows = []
    previous_outgoing = 0
    weight = (6, 6, 0, 0, 0)
    _, pins = native_inputs(repository)
    terminal = read(terminal_path)
    if ((terminal["colours"], terminal["source_length"], terminal["target_length"], terminal["scan_sha256"])
            != (4, 11, 12, digest(scan_path)) or [r["parity"] for r in terminal["maps"]] != [-1, 1]):
        raise ValueError("The terminal map belongs to a different complex")
    for record in terminal["maps"]:
        if [c["prime"] for c in record["checks"]] != [1000003, 1000033] or any(
                c["minor"]["rank"] != record["target"] or not 0 < c["minor"]["determinant"] < c["prime"]
                for c in record["checks"]):
            raise ArithmeticError("The terminal determinant does not attain its target dimension")
    terminal_rank = sum(record["target"] for record in terminal["maps"])
    if terminal_rank != dimensions[12]:
        raise ArithmeticError("The two terminal parities do not exhaust the independent character")
    with ZipFile(archive_path) as archive:
        scope = json.loads(archive.read("scope.json"))
        if (scope != dict(colours=4, prime=1000003, weights=[list(weight)], source_sha256=pins, through_length=10)
                or len(archive.namelist()) != 11 or dimensions[0] != 0):
            raise ValueError("The map archive has a different scope")
        for y in range(1, 11):
            member = f"6-6-0-0-0/{y}.json"
            record = json.loads(archive.read(member))
            dim = dimensions[y]
            if ((record["mode"], record["gauge"], record["sector"], record["length"], record["j"],
                 record["cochains"], record["prime"], record["seed"]) !=
                    ("classical_Cartan_kernel", "SU4", [0, 0, 0, 6, 6], y, 36, dim, 1000003,
                     seed_for(4, 1000003, member))):
                raise ValueError(("The native map and independent character disagree", y))
            incoming = outgoing = joint = 0
            if dim:
                if (record["parent"], record["next"]) != (dimensions[y - 1], dimensions[y + 1]):
                    raise ValueError(("Incorrect adjacent dimensions", y))
                incoming = checked_minor(record["incoming"], dim, dimensions[y - 1], 1000003)
                outgoing = checked_minor(record["outgoing"], dimensions[y + 1], dim, 1000003)
                joint = checked_minor(record["outgoing_and_Cartan"], record["stacked_rows"], dim, 1000003)
            stable_image = sum(sign * products[w].get(y, {}).get("diagonal_rank", 0)
                               for sign, w in zip((1, -1), weights, strict=True))
            primitive = int(y == family["length"])
            if (previous_outgoing != incoming or dim - incoming - joint != 0
                    or dim - incoming - outgoing != stable_image + primitive):
                raise ArithmeticError(("Upper and constructive lower bounds do not meet", y))
            previous_outgoing = outgoing
            rows.append(dict(length=y, dimension=dim, incoming=incoming, outgoing=outgoing,
                             joint=joint, products_of_translated_traces=stable_image, primitive=primitive))
    for y, outgoing in ((11, terminal_rank), (12, 0)):
        # At maximal length no further split exists. Exactness bounds the
        # stacked rank by the same number as the outgoing map at both lengths.
        if dimensions[y] != previous_outgoing + outgoing:
            raise ArithmeticError(("The terminal dimensions and maps leave an unresolved class", y))
        rows.append(dict(length=y, dimension=dimensions[y], incoming=previous_outgoing, outgoing=outgoing,
                         joint=outgoing, products_of_translated_traces=0, primitive=0))
        previous_outgoing = outgoing
    products_by_length = {r["length"]: r["products_of_translated_traces"] for r in rows}
    copies = sum(products_by_length.values()) + sum(r["primitive"] for r in rows)
    by_level = {j: copies * d for j, d in survival["permanent_by_level"].items()}
    return dict(colours=4, diagram=weights[0], input_sha256={p.name: digest(p) for p in
                (archive_path, terminal_path, family_path, scan_path, survival_path)}, by_length=rows,
                permanent_by_level=by_level, permanent=sum(by_level.values()),
                ordinary_product_ranks={str(w): ranks for w, ranks in products.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The full rectangle calculation differs")
    print([(row["length"], row["products_of_translated_traces"], row["primitive"])
           for row in result["by_length"] if row["products_of_translated_traces"] or row["primitive"]])
