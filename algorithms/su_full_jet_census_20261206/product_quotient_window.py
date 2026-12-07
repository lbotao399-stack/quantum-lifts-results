"""Resolve ordinary weights from exact Taylor multiplicities modulo proper products."""
import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, highest_columns
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from frontier import CUTOFFS
from review_rotation_page_indices import native_cochains
from schur_characters import branching, transpose


def diagram_quotients(data, n, source, census):
    lengths, pins = known_lengths(data, n, source, census)
    cutoff = CUTOFFS[n]
    quotient = {}

    def load(stem):
        path = data / f"su{n}-{stem}.json"
        pins[path.name] = digest(path)
        return read(path)

    def put(shape, count):
        if count < 0 or (shape in quotient and quotient[shape] != count):
            raise ArithmeticError(("Inconsistent proper-product codimension", shape, count))
        quotient[shape] = count

    small = load("schur8")
    if (small["columns"] != ["stable_cochains", "finite_cochains", "cohomology", "stable_image", "products"]
            or load("schur8-review")["certificate_sha256"] != pins[f"su{n}-schur8.json"]):
        raise ValueError("The low-degree product certificate differs")
    for layer in small["degrees"]:
        for shape, row in zip(layer["diagrams"], layer["multiplicities"], strict=True):
            if shape:
                put(tuple(shape), sum(row[2::5]) - sum(row[4::5]))
    higher = load("dressing-characters")
    if load("dressing-characters-review")["packet_sha256"] != pins[f"su{n}-dressing-characters.json"]:
        raise ValueError("The higher product characters differ from their review")
    for layer in higher["degrees"]:
        for row in layer["diagrams"]:
            put(tuple(row["diagram"]), sum(row["cohomology"]) - sum(row["products"]))

    # A trace generator of length y gives one hook with a column of height y.
    # The vacuum is removed throughout the positive-degree translation module.
    axes = data / "one-direction-review.json"
    pins[axes.name] = digest(axes)
    if load("taylor-hooks")["input_sha256"][axes.name] != pins[axes.name]:
        raise ValueError("The one-direction current-algebra input differs")
    for q in range(1, cutoff // 2 + 1):
        for width in range(1, q + 1):
            put((width,) + (1,) * (q - width), int(2 <= q - width + 1 <= n))
    for stem, field in (("taylor-hooks", "hooks"), ("full-window-hooks", "new_diagrams")):
        for row in load(stem)[field]:
            width, q = row["first_row"], row["degree"]
            put((width,) + (1,) * (q - width), sum(v[-2] - v[-1] for v in row["sectors"]))

    # Beyond the largest native single-graviton degree every graviton is a proper product.
    bmn = load("bmn-sources")
    if bmn["upstream_git_blob"] != SOURCE_BLOBS[n]:
        raise ValueError("The derivative-free census has a different source")
    for theta, rows in highest_columns(source, n).items():
        if sum(theta) > n + 2 and all(row[4] == row[5] for row in rows):
            put(transpose(tuple(i for i in theta if i)), 0)
    for shape, h in lengths.items():
        if not any(h):
            put(shape, 0)

    # A positive weight character can vanish only if every summand there vanishes.
    if n == 3:
        one = load("level25-cohomology")["one_dot"]
        three = load("level25-complete")["three_dot"]
        saturated = [((1, 0, 4, 4, 3), one["cohomology"], one["products"]),
                     ((2, 1, 3, 3, 2), three["dimension"], three["products"])]
        for row in load("degree11-pure")["diagrams"]:
            put(tuple(row["diagram"]), sum(v["translated_seed"] for v in row["by_length"].values()))
    else:
        complete = load("level23-complete")
        if complete["columns"] != ["weight", "cohomology", "products", "translations", "intersection", "joint_quotient"]:
            raise ValueError("Different level-23 product columns")
        saturated = [(tuple(w), h, p) for w, h, p, *_ in complete["charges"]
                     if w in ([1, 0, 4, 3, 3], [2, 1, 3, 2, 2])]
        if len(saturated) != 2:
            raise ValueError("A balanced level-23 product determination is missing")
    for weight, h, p in saturated:
        if not h or h != p:
            raise ArithmeticError(("The measured weight has an indecomposable class", weight))
        for shape in branching(weight):
            put(shape, 0)
    return quotient, pins


def calculate(data, n, source, census, charges, mixed=None):
    quotient, pins = diagram_quotients(data, n, source, census)
    if mixed is not None:
        supplement = read(mixed)
        review = mixed.with_name(mixed.stem+"-review.json")
        earlier = data/f"su{n}-product-quotient-window.json"
        if (supplement["colours"] != n or supplement["input_sha256"].get(earlier.name) != digest(earlier)
                or read(review)["packet_sha256"] != digest(mixed)
                or read(earlier)["diagram_codimensions"] != [[list(s),k] for s,k in sorted(quotient.items())]):
            raise ValueError("The mixed product faces require the same reviewed base quotients")
        pins.update({p.name:digest(p) for p in (mixed,review,earlier)})
        for s,k in supplement["all_diagrams"]:
            if k < 0 or quotient.setdefault(tuple(s),k)!=k:
                raise ArithmeticError("A mixed-face quotient changes a preceding determination")
    measured = read(charges)
    receipt = charges.with_name(charges.stem + "-review.json")
    pins.update({p.name: digest(p) for p in (charges, receipt)})
    finite = data / f"su{n}-cochains.csv.gz"
    pins[finite.name] = digest(finite)
    if (measured["colours"] != n or measured["cutoff"] != CUTOFFS[n]
            or measured["input_sha256"].get(census.name) != pins[census.name]
            or measured["input_sha256"].get(finite.name) != pins[finite.name]
            or read(receipt)["packet_sha256"] != pins[charges.name]):
        raise ValueError("The exact classical dimensions use a different certificate")
    classical = {tuple(w): h for w, h, _ in measured["exact_ordinary_charges"]}
    native = native_cochains(finite, n, CUTOFFS[n])
    if len(classical) != measured["totals"]["exact_classical_charges"]:
        raise ValueError("Duplicate or missing exact classical charges")

    @cache
    def codimension(w):
        if min(w) < 0 or not any(w):
            return 0
        pieces = branching(w)
        if pieces.keys() <= quotient.keys():
            return sum(m * quotient[s] for s, m in pieces.items())
        return None

    levels, rows = {}, []
    for w in sorted(native):
        if not any(w):
            continue
        j = 2 * sum(w) + sum(w[:2])
        counts = levels.setdefault(j, Counter())
        counts["charges"] += 1
        value = codimension(w)
        if value is None:
            continue
        counts["exact_product_quotients"] += 1
        counts["quotient_dimension"] += value
        a, b, *theta = w
        joint = None
        if value == 0:
            joint = 0
        else:
            parents = [codimension((a-i, b-k, *theta)) for i, k in ((1, 0), (0, 1), (1, 1))]
            if None not in parents:
                joint = value - parents[0] - parents[1] + parents[2]
        if joint is not None:
            if not 0 <= joint <= value:
                raise ArithmeticError(("Invalid quotient by products and translations", w))
            counts["exact_joint_quotients"] += 1
            counts["joint_dimension"] += joint
        h = classical.get(w)
        if h is not None:
            if h < value:
                raise ArithmeticError(("Product codimension exceeds cohomology", w))
            counts["exact_product_ranks"] += 1
            counts["cohomology_at_exact_ranks"] += h
            counts["product_rank"] += h - value
        rows.append([w, h, value, joint])
    return dict(colours=n, cutoff=CUTOFFS[n], input_sha256=dict(sorted(pins.items())),
                derivative_free_blob=SOURCE_BLOBS[n],
                diagram_codimensions=[[s, quotient[s]] for s in sorted(quotient)],
                levels=dict(sorted(levels.items())), total=sum(levels.values(), Counter()),
                columns=["positive_weight", "classical_dimension", "quotient_by_products", "quotient_by_products_and_translations"],
                charges=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--colours", type=int, choices=(3, 4), required=True)
    parser.add_argument("--mixed", type=Path, help="Include the reviewed mixed-face product minors")
    for name in ("source", "census", "charges"):
        parser.add_argument("--" + name, type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.data, args.colours, args.source, args.census, args.charges, args.mixed)
    raw = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The product quotients differ")
    print(result["total"])
