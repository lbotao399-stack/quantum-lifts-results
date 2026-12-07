"""Bound each level-25 Taylor summand between its signed index and native adjacent ranks."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from orbit_level import dimensions
from polarized_cochains import polarized_column
from review_rotation_minors import checked_minor, highest_dimensions
from review_schur_census import coefficients
from rotation_minors import native_inputs, seed_for
from schur_characters import branching, partitions
from schur_survivors import parity_index


def native_bounds(repository, data, pins):
    character_hash = digest(data/"su3-cochains.csv.gz")
    bounds = {}
    for stem in ("su3-level25-rotations", "su3-degree12-narrow-flavour"):
        packet = stem + (".zip" if stem.endswith("rotations") else "-minors.zip")
        receipt = stem + "-review.json"
        result = read(data/receipt)
        pins.update({k: digest(data/k) for k in (packet, receipt)})
        if (result["archive_sha256"] != pins[packet] or result["cochains_sha256"] != character_hash
                or (result["colours"], result["minor_prime"], result["check_prime"]) != (3, 1000003, 1000033)):
            raise ValueError("The two-prime Cartan and adjacent minors do not agree on their inputs")
        for row in result["weights"]:
            w = tuple(row["weight"])
            if w in bounds or [b["length"] for b in row["lengths"]] != list(range(1, 13)):
                raise ValueError("A rotation weight is repeated or incomplete")
            bounds[w] = [b["cochains"]-b["incoming"]-b["outgoing"] for b in row["lengths"]]
    _, sources = native_inputs(repository)
    cpp = Path(__file__).with_name("adjacent_rotation.cpp")
    ordinary = dimensions(data, 3, 25)
    for label in ("533", "542", "632"):
        packet = f"su3-level25-adjacent-{label}.zip"
        pins[packet] = digest(data/packet)
        with ZipFile(data/packet) as archive:
            first = json.loads(archive.read("minors.json"))
            result = json.loads(archive.read("review.json"))
        w = (1, 0, *map(int, label))
        native = list(w[2:]+w[:2])
        tag = "-".join(map(str,w))
        if (w in bounds or result["weight"] != list(w) or result["level"] != 25
                or result["colours"] != 3 or result["character_sha256"] != character_hash
                or result["source_sha256"] != {**sources, cpp.name:digest(cpp)}
                or (result["prime"], result["check_prime"]) != (1000003, 1000033)
                or result["check_seed"] != seed_for(3, 1000033, tag+"/chain")
                or first["gauge"] != "SU3" or first["sector"] != native
                or first["mode"] != "adjacent_rotation_minors" or first["j"] != 25
                or first["seed"] != seed_for(3, 1000003, tag+"/adjacent")
                or first["prime"] != result["prime"] or len(result["lengths"]) != 12):
            raise ValueError("The bounded-frame calculation does not cover the registered charge")
        if label in ("542", "632"):
            reviewer = cpp.with_name("review_adjacent_edge.cpp")
            if result.get("edge_review") != dict(after_length=6, source_sha256={reviewer.name:digest(reviewer)}):
                raise ValueError("The streamed rank implementation differs")
        if label == "632":
            producer = cpp.with_name("adjacent_edge_minor.cpp")
            if first.get("edge_source_sha256") != {producer.name:digest(producer)}:
                raise ValueError("The separately framed minors use a different implementation")
        dims = highest_dimensions(ordinary, w)
        upper, incoming = [], 0
        for y, (edge, b) in enumerate(zip(first["edges"], result["lengths"], strict=True), 1):
            if (edge["source"], edge["target"]) != (dims[y], dims[y+1]):
                raise ValueError("An edge omits finite-colour cochains")
            if label == "632" and edge["seed"] != seed_for(3, 1000003, tag+f"/minor/{y}"):
                raise ValueError("The independently framed minor has a different seed")
            outgoing = checked_minor(edge["minor"], edge["target"], edge["source"], result["prime"])
            if (edge["length"], b["length"], b["dimension"], b["incoming"], b["outgoing"],
                    b["cohomology_upper"]) != (y, y, edge["source"], incoming, outgoing,
                                               edge["source"]-incoming-outgoing):
                raise ValueError("A sparse-chain minor disagrees with its independent calculation")
            upper.append(b["cohomology_upper"])
            incoming = outgoing
        bounds[w] = upper
    return bounds


def calculate(repository, data):
    names = ("su3-one-dot-product-diagrams.json", "su3-levels25-26-indices.json",
             "su3-degree11-complete.json", "su3-degree10-census.json", "su3-cartan-target-support.json",
             "su3-level24-dressings.json", "su3-cochains.csv.gz")
    products, indices, eleven, ten, nine, previous = [read(data/k) for k in names[:-1]]
    pins = {k: digest(data/k) for k in names}
    if (products["input_sha256"][names[1]] != pins[names[1]]
            or indices["input_sha256"][names[2]] != pins[names[2]]
            or ten["degree_ten"]["diagram_count"] != len(partitions(10))
            or len(ten["degree_ten"]["detected"]) != len(partitions(10))
            or eleven["diagrams"] != len(partitions(11))
            or nine["by_degree"]["9"]["permanent_charges"] != 715
            or min(eleven["vanishing_through_level"].values()) < 25):
        raise ValueError("The lower-degree cohomology or the page exclusions are incomplete")
    shapes, _ = coefficients(12, repository)
    colour = colour_traces(repository)
    from exact_dims import character
    signed = {}
    narrow_and_hooks = {s for s in shapes if s[0] <= 3 or len(s) == 1 or s[1] == 1}
    proved = set()
    witnesses = []
    for w, lengths in sorted(native_bounds(repository, data, pins).items()):
        mult = rotation_character(w, shapes)
        for s in mult:
            if s not in signed:
                pair = Counter()
                for y in range(13):
                    for parity, count in polarized_column(3, s, y, colour, character).items():
                        pair[parity] += parity * (-1)**y * count
                signed[s] = [pair[-1], pair[1]]
        lower = sum(m*sum(map(abs, signed[s])) for s,m in mult.items())
        if min(lengths) < 0 or sum(lengths) != lower:
            raise ArithmeticError(("The signed character and the adjacent-rank upper bound differ", w, lower, lengths))
        proved.update(mult)
        witnesses.append(dict(weight=w, lengths=lengths, index_lower=lower,
                              diagrams=[dict(diagram=s, multiplicity=m) for s,m in sorted(mult.items())]))

    table = dimensions(data, 3, 25)
    needed = {s for w in table if sum(w) == 12 for s in branching(w)} - narrow_and_hooks
    copies = {tuple(r["diagram"]): r["lengths"] for r in products["wide_proper_product_lower"]}
    if not needed <= proved or set(copies) != needed:
        raise ValueError("A four-column diagram at this physical level lacks an upper or lower witness")
    for s, lengths in copies.items():
        if [sum(lengths[1::2]), sum(lengths[0::2])] != signed[s] or min(signed[s]) < 0:
            raise ArithmeticError("The proper products do not exhaust the cohomology")
    # The narrow diagrams have the exact derivative-free multiplicities; the
    # wider hooks have their separate length-resolved native determinants.
    one = indices["levels"]["25"]["by_degree"]["12"]
    target = products["one_dot"]
    if target["permanent_proper_product_lower"] != one["narrow"] + one["wide_hooks"] + one["additional"]:
        raise ArithmeticError("The one-dot lower and upper counts differ")
    degrees = {}
    for w, sectors in table.items():
        degree = sum(w)
        h = parity_index(sectors, degree)
        if degree not in (9, 10, 11, 12) or min(h) < 0:
            raise ValueError("Unexpected Taylor degree or index sign")
        degrees.setdefault(degree, Counter()).update(charges=1, negative=h[0], positive=h[1])
    for degree, row in degrees.items():
        prior = indices["levels"]["25"]["by_degree"][str(degree)]
        if [row["negative"], row["positive"]] != [prior["negative_index_bound"], prior["positive_index_bound"]]:
            raise ArithmeticError("The ordinary-charge character differs")
    cohomology = sum(r["negative"]+r["positive"] for r in degrees.values())
    if cohomology != indices["levels"]["25"]["permanent_lower"] or len(table) != indices["levels"]["25"]["charges"]:
        raise ArithmeticError("The 510-charge inventory and the exact total disagree")
    return dict(colours=3, level=25, input_sha256=pins, witnesses=witnesses,
                exact_four_column_nonhook=[dict(diagram=s, by_length=copies[s]) for s in sorted(needed)],
                by_degree=dict(sorted(degrees.items())), ordinary_charges=len(table), permanent=cohomology,
                cumulative_permanent=previous["full"]["cumulative_permanent"] + cohomology,
                one_dot=dict(charges=target["charges"], cohomology=target["permanent_proper_product_lower"],
                             products=target["permanent_proper_product_lower"], translations=target["translations"],
                             intersection=target["translations"], primitive=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    record = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif raw != args.verify.read_bytes():
        raise ArithmeticError("The exact physical level-25 cohomology differs")
    print(record["permanent"], record["cumulative_permanent"], record["one_dot"])
