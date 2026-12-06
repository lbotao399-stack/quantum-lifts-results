"""Bound spin-one cohomology from the scalar row and a literal spin-two image minor."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

def highest_column(characters, group, weight):
    if (characters["group"] != group or characters["level"] != 30 or len(weight) != 3
            or min(weight) < 0 or sum(weight) != 15 or tuple(sorted(weight, reverse=True)) != weight):
        raise ValueError("Expected a dominant flavour weight at level 30")
    column, = (c for c in characters["columns"] if tuple(c["weight"]) == weight)
    return column


def review_paired(repository, libraries, packet):
    from compressed_images import setup
    from modular_minors import determinant
    from paired_sources import expression
    from shared_trace_evaluation import evaluate
    from singlet_contractions import check_invariance

    classes = setup(repository)
    from fortuity.bmn.words import Q_expr, charges_of_content, content
    from protected import graph_expr

    group, weight = packet["group"], tuple(packet["highest_weight"])
    if (packet["level"], packet["spin"], packet["prime"], packet["construction"]) != (30, 2, 251, "paired_flavour_slots"):
        raise ValueError("Unexpected source, spin or prime")
    rows = []
    for i, (raw, assignment) in enumerate(packet["witnesses"]):
        layout = tuple(map(tuple, raw))
        source = expression(weight, layout, assignment)
        if not source or any(charges_of_content(content(w)) != (2, *weight) for w in source):
            raise ArithmeticError("The reconstructed integral source has the wrong charge")
        check_invariance(source, singlet=weight == (5, 5, 5))
        variation = Q_expr(source)
        if Q_expr(variation):
            raise ArithmeticError("The second integral variation must vanish")
        image = {w: c for (_, w), c in graph_expr(variation).items()}
        rows.append((i, sum(trace.count(1) for trace in layout), image))
    joint, total, controls = evaluate(group, 251, packet["width"], rows, packet["probes"],
                                      classes, libraries, symbolic=True)
    if sha256(joint.astype("<u2", copy=False).tobytes()).hexdigest() != packet["evaluation_sha256"]:
        raise ArithmeticError("Literal and native image coordinates differ")
    det = determinant(joint[:, packet["evaluation_columns"]], 251)
    if not det or det != packet["determinant"] or len(rows) != packet["rank_lower"]:
        raise ArithmeticError("The image minor differs")
    return dict(group=group, highest_weight=list(weight), spin=2, prime=251, determinant=det,
                outgoing_lower=len(rows), nilpotence_checks=len(rows),
                root_equations=(4 if weight == (5, 5, 5) else 2)*len(rows),
                joint_coordinates=joint.size, literal_trace_values=total, numpy_controls=controls)


def read_archive(archive):
    names = ("boundary.json", "review.json", "products.json")
    if sorted(archive.namelist()) != sorted(names):
        raise ValueError("Incomplete or duplicate spin-one packet")
    return tuple(json.loads(archive.read(name)) for name in names)


def checked(archive, group, characters):
    packet, review, products = read_archive(archive)
    weight = tuple(packet["highest_weight"])
    column = highest_column(characters, group, weight)
    rank, width = packet["rank_lower"], packet["width"]
    cols = packet["evaluation_columns"]
    if (packet["group"] != group or packet["level"] != 30 or packet["spin"] != 2
            or packet["prime"] != 251 or not 0 < packet["determinant"] < 251
            or not 0 <= rank == len(packet["witnesses"]) == len(cols) == len(set(cols))
            or any(i < 0 or i >= width for i in cols)
            or any(packet[k] != review[k] for k in ("group", "highest_weight", "spin", "prime", "determinant"))
            or review["outgoing_lower"] != rank or review["joint_coordinates"] != rank*width
            or review["root_equations"] != rank*(4 if weight == (5, 5, 5) else 2)
            or review["nilpotence_checks"] != rank
            or (rank > 0 and min(review["literal_trace_values"], review["numpy_controls"]) <= 0)
            or (rank == 0 and packet["determinant"] != 1)):
        raise ArithmeticError("Invalid reviewed spin-two image")
    lower = products["rank"]
    if (products["group"] != group or tuple(products["weight"]) != weight or products["spin"] != 1
            or products["prime"] != 1000003 or not 0 < products["determinant"] < products["prime"]
            or not lower == len(products["witnesses"]) == len(products["monomials"])
            or len({tuple(m) for m in products["monomials"]}) != lower
            or len(products["literal_trace_words"]) != lower or not all(products["literal_trace_words"])):
        raise ArithmeticError("Invalid proper-product minor")
    scalar, first = (b["dimension"] for b in column["blocks"][:2])
    upper = first - scalar - rank
    if lower > upper:
        raise ArithmeticError("The product and native boundary bounds cross")
    return weight, dict(cochains=first, outgoing=scalar, incoming_lower=rank, lower=lower, upper=upper)


def replay(repository, libraries, data, path):
    from highest_product_minor import certify
    from product_quotient import recipes_at

    with ZipFile(path) as archive:
        packet, receipt, products = read_archive(archive)
        group = packet["group"]
        with ZipFile(data/f"{group}.zip") as counts:
            weight, bounds = checked(archive, group, json.loads(counts.read("characters.json")))
    if packet.get("construction") == "paired_flavour_slots":
        recovered = review_paired(repository, libraries, packet)
    else:
        from singlet_images import review
        recovered = review(repository, libraries, data, packet, rank_only=True)
    if recovered != receipt:
        raise ArithmeticError("The reconstructed boundary receipt differs")
    family, allowed = recipes_at(group, weight, 1)
    allowed = set(map(tuple, allowed))
    if any(tuple(word) not in allowed for terms in products["witnesses"] for _, word in terms):
        raise ValueError("Product recipe outside the complete native inventory")
    integral = certify(group, family, products["witnesses"], weight, 1)
    if json.loads(json.dumps(integral)) != products:
        raise ArithmeticError("The integral product coefficients differ")
    return bounds


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--libraries", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    modes = parser.add_subparsers(dest="mode", required=True)
    build = modes.add_parser("discover")
    build.add_argument("--group", choices=("G2", "Sp3"), required=True)
    build.add_argument("--weight", type=int, nargs=3, required=True)
    build.add_argument("--limit", type=int, default=12000)
    build.add_argument("--batch", type=int, default=384)
    build.add_argument("--out", type=Path, required=True)
    check = modes.add_parser("replay")
    check.add_argument("archive", type=Path)
    a = parser.parse_args()
    repository, libraries = a.repository.resolve(), a.libraries.resolve()
    if a.mode == "replay":
        print(replay(repository, libraries, a.data, a.archive))
    else:
        from compressed_images import setup
        from highest_product_minor import run as product_minor
        from paired_sources import discover

        weight = tuple(a.weight)
        with ZipFile(a.data/f"{a.group}.zip") as archive:
            column = highest_column(json.loads(archive.read("characters.json")), a.group, weight)
        products = product_minor(repository, a.group, weight, 1, 16)
        scalar, first = (b["dimension"] for b in column["blocks"][:2])
        packet = discover(a.group, column, 2, first-scalar-products["rank"], a.limit, a.batch,
                          setup(repository), libraries)
        packet.update(level=30, construction="paired_flavour_slots")
        a.out.write_text(json.dumps(packet, separators=(",", ":"))+"\n")
        print("spin-one bounds", products["rank"], first-scalar-packet["rank_lower"])
