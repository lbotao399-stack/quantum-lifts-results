"""Recover length-resolved permanent cohomology wherever all degree-twelve summands are known."""
import argparse
from collections import Counter
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns, weight_multiplicity
from bmn_taylor_descendants import restrict_character
from degree_ten_census import digest, read
from orbit_level import dimensions
from review_schur_census import coefficients
from schur_characters import branching, transpose
from schur_survivors import parity_index


def level26(data, columns, complete, indices):
    native = dimensions(data, 3, 26)
    derivative_free = {v: sum(block[4] for block in blocks) for v,blocks in columns.items() if sum(v) == 13}
    by_degree, unclassified = {}, []
    for w, sectors in sorted(native.items()):
        q = sum(w)
        signed = parity_index(sectors, q)
        if min(signed) < 0 or q not in (9, 10, 11, 12, 13):
            raise ArithmeticError("Unexpected parity character or Taylor degree at level 26")
        h = sum(signed)
        count = by_degree.setdefault(q, Counter())
        count["charges"] += 1
        if q == 12:
            if w not in complete:
                unclassified.append(w)
                count["remaining_index_lower"] += h
                continue
            if h != complete[w]:
                raise ArithmeticError("The length-resolved dimension differs from the native character")
        if q == 13:
            ordinary = 0
            for v,d in derivative_free.items():
                m = weight_multiplicity(v, w[2:])
                if m != flavour_character(v)[w[2:]]:
                    raise ArithmeticError("The two derivative-free flavour characters differ")
                ordinary += m*d
            if any(w[:2]) or h != ordinary:
                raise ArithmeticError("The derivative-free cohomology differs from the index")
        count.update(complete_charges=1, permanent=h)
    for q,r in by_degree.items():
        if r["charges"] != indices["by_degree"][str(q)]["charges"]:
            raise ValueError("The frozen charge count differs at level 26")
    permanent = sum(r["permanent"] for r in by_degree.values())
    remaining = by_degree[12]["remaining_index_lower"]
    if permanent + remaining != indices["permanent_lower"] or len(native) != indices["charges"]:
        raise ArithmeticError("The disjoint level-26 bounds do not add to the earlier total")
    return dict(by_degree=by_degree, complete_charges=len(native)-len(unclassified), permanent=permanent,
                remaining_charges=unclassified, remaining_index_lower=remaining)


def calculate(repository, data, source):
    names = ("su3-level25-cohomology.json", "su3-degree12-restriction.json", "su3-narrow-ward.json",
             "su3-taylor-hooks.json", "su3-full-window-hooks.json", "su3-levels25-26-indices.json",
             "su3-degree11-complete.json", "su3-cochains.csv.gz")
    exact, restriction, ward, hooks, extra, indices, eleven = [read(data/name) for name in names[:-1]]
    pins = {name: digest(data/name) for name in names}
    if (exact["input_sha256"]["su3-cochains.csv.gz"] != pins["su3-cochains.csv.gz"]
            or restriction["upstream_git_blob"] != SOURCE_BLOBS[3]
            or restriction["input_sha256"]["su3-cochains.csv.gz"] != pins["su3-cochains.csv.gz"]
            or ward["input_sha256"]["su3-degree12-restriction.json"] != pins["su3-degree12-restriction.json"]
            or extra["input_sha256"]["su3-taylor-hooks.json"] != pins["su3-taylor-hooks.json"]
            or indices["input_sha256"]["su3-degree11-complete.json"] != pins["su3-degree11-complete.json"]
            or min(eleven["vanishing_through_level"].values()) < 26):
        raise ValueError("The Taylor, native and page certificates have different inputs")

    lengths = {}
    columns = highest_columns(source, 3)
    for flavour, blocks in columns.items():
        if sum(flavour) == 12:
            shape = transpose(tuple(i for i in flavour if i))
            vector = [0]*13
            for spin, block in enumerate(blocks):
                if block[4] != block[5]:
                    raise ArithmeticError("An unaccounted derivative-free class occurs")
                vector[12-spin] = block[4]
            lengths[shape] = vector
    for row in hooks["hooks"] + extra["new_diagrams"]:
        if row["degree"] != 12:
            continue
        width = row["first_row"]
        shape = (width,) + (1,)*(12-width)
        if shape in lengths:
            raise ValueError("A Taylor hook occurs twice")
        vector = [0]*13
        for sector in row["sectors"]:
            y, p = sector[:2]
            h = sector[-2]
            if h and p != (-1)**y:
                raise ArithmeticError("The signed index misses a hook component")
            vector[y] += h
        lengths[shape] = vector
    older = set(lengths)
    for row in exact["exact_four_column_nonhook"]:
        shape = tuple(row["diagram"])
        if shape in lengths or len(row["by_length"]) != 13 or min(row["by_length"]) < 0:
            raise ValueError("Invalid four-column product summand")
        lengths[shape] = row["by_length"]

    possible_targets = restrict_character({tuple(r["target"]): {int(y): count for y,count in r["lengths"].items()}
                                           for r in ward["remaining_channels"]})
    shapes, power_sums = coefficients(12, repository)
    measurements, rows = {}, []
    for level in range(24, 31):
        native = dimensions(data, 3, level)
        total = Counter()
        for w in sorted(w for w in native if sum(w) == 12):
            total["registered_charges"] += 1
            multiplicities = branching(w)
            if [multiplicities.get(s, 0) for s in shapes] != power_sums[w]:
                raise ArithmeticError("Strip tableaux and signed cycle characters differ")
            if not multiplicities.keys() <= lengths.keys():
                continue
            h = [sum(m*lengths[s][y] for s,m in multiplicities.items()) for y in range(13)]
            if [sum(h[1::2]), sum(h[0::2])] != parity_index(native[w], 12):
                raise ArithmeticError(("Length multiplicities and the native parity character disagree", w))
            if w in possible_targets and any(possible_targets[w].values()):
                raise ArithmeticError(("An allowed higher-page image could remove a component", w))
            total.update(complete_charges=1, permanent=sum(h))
            if not multiplicities.keys() <= older:
                total.update(additional_complete_charges=1, permanent_in_additional_charges=sum(h))
            rows.append(dict(weight=w, level=level, permanent_by_length=h))
        measurements[level] = total
    if measurements[25]["permanent"] != exact["one_dot"]["cohomology"]:
        raise ArithmeticError("The independent character reconstruction differs at level 25")
    complete26 = {r["weight"]:sum(r["permanent_by_length"]) for r in rows if r["level"] == 26}
    return dict(colours=3, degree=12, input_sha256=pins, derivative_free_blob=SOURCE_BLOBS[3],
                known_diagrams=[dict(diagram=s, by_length=lengths[s]) for s in sorted(lengths)],
                by_level=measurements, charges=rows, level26=level26(data,columns,complete26,indices["levels"]["26"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.source)
    raw = (json.dumps(record, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif raw != args.verify.read_bytes():
        raise ArithmeticError("The physical length and charge census differs")
    print(record["by_level"])
