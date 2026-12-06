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
    if any(lo > hi for lo, hi in zip(lower, upper)):
        raise ArithmeticError("The certified dimensions contradict one another")
    return dict(group=group, level=30, weight=weight, dimensions=counts, outgoing=ranks,
                products=factors, proper_lower=lower, cohomology_upper=upper,
                complete=(lower == upper), joint_coordinates=entries)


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
