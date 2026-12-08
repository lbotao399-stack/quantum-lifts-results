"""Compute the complete one-dot product character over the certificate prime."""
import argparse
from collections import Counter
import json
from math import lcm
from pathlib import Path
from zipfile import ZipFile

from cartan_dressings import Diagonal, PRIME, iter_dressings, native_parents
from cartan_level_span import compact_span
from degree_ten_census import digest, read
from low_levels import native
from orbit_level import dimensions, dominant
from sparse_minor import minor
from weight_columns import classes, name


def check_factors(base):
    # A proper split of twelve positive slots has at most ten slots on either
    # side: the one-slot invariant is a trace of a single traceless letter.
    # The three flavour rotations fix the direction of the single dotted slot.
    counts = Counter()
    with ZipFile(base) as archive:
        for dots in (0, 1):
            for degree in range(max(1, dots), 11):
                total = degree - dots
                for i in range(total + 1):
                    for j in range(total - i + 1):
                        w = (dots, 0, i, j, total - i - j)
                        record = json.loads(archive.read(name(3, w)))
                        if tuple(record["weight"]) != w or record.get("colours", 3) != 3:
                            raise ValueError(("Unexpected parent", w))
                        diagonal = Diagonal(3, w)
                        counts["charges"] += 1
                        for (length, parity), vectors in classes(record).items():
                            if degree == 1 or parity != (-1)**length:
                                raise ValueError(("Unexpected lower-class parity or degree", w, length))
                            coordinates = {}
                            columns = []
                            for vector in vectors:
                                scale = lcm(*(int(c.q) for c in vector.values()))
                                terms = {word: int(c*scale) for word, c in vector.items()}
                                polynomial = diagonal.expression(terms)
                                columns.append({coordinates.setdefault(k, len(coordinates)): c % PRIME
                                                for k, c in polynomial.items() if c % PRIME})
                            witness = minor(len(coordinates), columns)
                            if len(witness["columns"]) != len(vectors):
                                raise ArithmeticError(("The integral parent basis drops rank", w, length))
                            counts.update(blocks=1, independent_classes=len(vectors))
                        diagonal.word.cache_clear()
                        diagonal.trace.cache_clear()
    return dict(counts)


def calculate(repository, data, base):
    parent_path = data / "su3-level22-parents-review.json"
    span_path = data / "su3-level25-one-dot-span.zip"
    review_path = data / "su3-level25-one-dot-span-review.json"
    character_path = data / "su3-cochains.csv.gz"
    parent, review = read(parent_path), read(review_path)
    pins = {p.name: digest(p) for p in (parent_path, span_path, review_path, character_path)}
    if ((parent["colours"], parent["through"], parent["representative_sha256"]) != (3, 22, digest(base))
            or parent["previous_sha256"] != read(data/"su3-level21-parents-review.json")["representative_sha256"]
            or parent["factors_sha256"] != read(data/"su3-level19-parents-review.json")["representative_sha256"]
            or parent["span_sha256"] != digest(data/"su3-level22-span.zip")
            or parent["review_sha256"] != digest(data/"su3-level22-span-review.json")
            or review["archive_sha256"] != pins[span_path.name]
            or review["charge_scope"] != {"dotted_degree": 1}):
        raise ValueError("Wrong ordinary-charge certificates or parent representatives")
    su = native(repository)
    factors = check_factors(base)
    native_charges = dimensions(data, 3, 25)
    weights = {dominant(w) for w in native_charges if sum(w[:2]) == 1}
    result = []
    with ZipFile(span_path) as archive:
        scope = json.loads(archive.read("level.json"))
        if scope["inputs"] != dict(base_sha256=parent["representative_sha256"],
                                   character_sha256=pins[character_path.name]):
            raise ValueError("The signed index and the lower representatives differ")
        for w in sorted(weights):
            packet = json.loads(archive.read("-".join(map(str, w)) + ".json"))
            lower = {r["length"]: r["products"] for r in packet["nonzero_sectors"]}
            if tuple(packet["weight"]) != w:
                raise ValueError("Wrong ordinary product charge")
            parents = native_parents(base, 3, w)
            diagonal = Diagonal(3, w)
            ranks = []
            for length in range(13):
                dressings = iter_dressings(su, diagonal, parents, w, length, (-1)**length)
                products = ((label, poly) for label, poly in dressings if len(label) == 8)
                # Elimination on every nonzero product column and every colour-row
                # orbit computes a rank over F_p. Selected rational minors alone
                # would only give lower bounds and could not be Weyl-subtracted.
                full = compact_span(products, diagonal)
                rank = full["dimension"] if full else 0
                if rank != lower.get(length, 0):
                    raise ArithmeticError(("The full product rank differs from the independent minor", w, length))
                ranks.append(rank)
            result.append(dict(weight=w, by_length=ranks))
            diagonal.word.cache_clear()
            diagonal.trace.cache_clear()
            print(w, sum(ranks), flush=True)
    return dict(colours=3, level=25, dotted_degree=1, prime=PRIME, input_sha256=pins,
                integral_parent_basis=factors, ordinary_product_ranks=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.base)
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif raw != args.verify.read_bytes():
        raise ArithmeticError("The one-dot product character differs")
