"""Assemble a complete ordinary-weight column from native boundary and product minors."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from compressed_images import setup
from review_three import dimensions, products
from three_flavour_products import ordinary_dimensions, proper_products


def boundary_rank(packet, review, group, weight, spin):
    expected = dict(group=group, weight=list(weight), spin=spin, prime=packet["prime"])
    if any(packet[key] != value or review[key] != value for key, value in expected.items()):
        raise ValueError("Incompatible boundary data")
    rank = len(packet["witnesses"])
    indices = packet["evaluation_columns"]
    if (packet["level"] != 30 or not 0 < packet["determinant"] == review["determinant"] < packet["prime"]
            or rank != packet["rank_lower"] or rank != review["rank"]
            or len(indices) != rank or len(set(indices)) != rank
            or any(not 0 <= i < packet["width"] for i in indices)
            or review["joint_coordinates"] != rank * packet["width"]):
        raise ArithmeticError("Invalid joint minor")
    return rank


def quotient_lower(packet, review, boundary, group, weight, spin, counts, ranks):
    fields = ("group", "weight", "spin", "prime", "incoming_rank", "product_rank_lower",
              "combined_rank", "determinant")
    if (any(packet[k] != review[k] for k in fields)
            or (packet["group"], packet["weight"], packet["spin"]) != (group, list(weight), spin)
            or not 0 <= spin < len(counts) - 1):
        raise ValueError("Incompatible image and product certificates")
    incoming = ranks[spin + 1]
    following = ranks[spin + 2] if spin + 2 < len(ranks) else 0
    if (packet["incoming_rank"] != incoming or counts[spin + 1] - following != incoming
            or boundary["prime"] != packet["prime"] or boundary["rank_lower"] != incoming):
        raise ArithmeticError("The adjacent maps do not exhaust the indicated source")
    recipes, columns = packet["recipes"], packet["columns"]
    width, lower = boundary["width"], packet["product_rank_lower"]
    if (len(recipes) != lower or len({tuple(r) for r in recipes}) != lower
            or len(packet["witnesses"]) != lower or any(len(r) < 2 for r in recipes)
            or packet["combined_rank"] != incoming + lower or len(columns) != incoming + lower
            or len(set(columns)) != len(columns) or any(not 0 <= c < width for c in columns)
            or review["literal_product_coordinates"] != width * lower
            or not 0 < packet["determinant"] < packet["prime"]):
        raise ArithmeticError("The combined noncommuting product minor is invalid")
    return lower


def assemble(repository, data, folder, group, weight, points):
    setup(repository)
    with ZipFile(data / f"{group}.zip") as archive:
        chars = json.loads(archive.read("characters.json"))
    counts = [sum(piece.values()) for piece in ordinary_dimensions(chars, weight)]
    if chars["group"] != group or chars["level"] != 30 or counts != dimensions(repository, group, 30, weight):
        raise ArithmeticError("The two complete ordinary-weight characters disagree")
    # At odd scalar degree every symplectic scalar is a boundary. For G2, the
    # balanced scalar equality implies the same assertion in every flavour.
    if group == "G2":
        with ZipFile(data / "balanced.zip") as archive:
            scalar = json.loads(archive.read("G2/scalars-review.json"))
        if (scalar["weight"] != [5, 5, 5] or scalar["cohomology_upper"] != 0 or
                scalar["verified_boundary_rank_lower"] != scalar["rational_dimension"]):
            raise ArithmeticError("Missing balanced exceptional scalar proof")
    ranks = [0, counts[0]]
    entries = 0
    for spin in range(2, len(counts)):
        packet = json.loads((folder / f"{spin}.json").read_bytes())
        review = json.loads((folder / f"{spin}-review.json").read_bytes())
        ranks.append(boundary_rank(packet, review, group, weight, spin))
        entries += review["joint_coordinates"]
    upper = [d - out - inc for d, out, inc in zip(counts, ranks, ranks[1:] + [0])]
    factors = [proper_products(group, weight, spin, points, 2026120601 + spin)
               for spin in range(len(counts))]
    lower = [products(group, weight, record) for record in factors]
    joint_spins = []
    for spin in range(len(counts) - 1):
        path = folder / f"products-at-{spin}.json"
        checked = folder / f"products-at-{spin}-review.json"
        if path.is_file() != checked.is_file():
            raise ValueError("The joint product packet and independent review must both be present")
        if path.is_file():
            packet, review = (json.loads(p.read_bytes()) for p in (path, checked))
            boundary = json.loads((folder / f"{spin+1}.json").read_bytes())
            native = quotient_lower(packet, review, boundary, group, weight, spin, counts, ranks)
            lower[spin] = max(lower[spin], native)
            joint_spins.append(spin)
    if any(lo > hi for lo, hi in zip(lower, upper)):
        raise ArithmeticError("The certified dimensions contradict one another")
    record = dict(group=group, level=30, weight=weight, dimensions=counts, outgoing=ranks,
                  products=factors, proper_lower=lower, cohomology_upper=upper,
                  complete=(lower == upper), joint_coordinates=entries)
    if joint_spins:
        record["noncommuting_product_spins"] = joint_spins
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--boundaries", required=True, type=Path)
    parser.add_argument("--group", required=True, choices=("G2", "Sp3"))
    parser.add_argument("--weight", required=True, type=int, nargs=3)
    parser.add_argument("--points", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.points < 1 or not args.weight[0] >= args.weight[1] >= args.weight[2] > 0:
        parser.error("Supply a positive point count and a dominant three-flavour weight")
    result = assemble(args.repository.resolve(), args.data, args.boundaries, args.group, tuple(args.weight), args.points)
    args.out.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(result["group"], result["weight"], result["proper_lower"], result["cohomology_upper"], result["complete"])
