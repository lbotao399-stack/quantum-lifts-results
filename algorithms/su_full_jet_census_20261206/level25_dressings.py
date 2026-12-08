"""Resolve the five- and seven-dot product and translation quotients at SU(3) level 25."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, dimensions, rename_weight
from schur_characters import branching, partitions
from schur_survivors import parity_index


def sector(data, dotted, word, native, parents, rectangle, pins):
    archive_name = f"su3-level25-{word}-dot-span.zip"
    receipt_name = f"su3-level25-{word}-dot-span-review.json"
    receipt = read(data/receipt_name)
    pins.update({k: digest(data/k) for k in (archive_name, receipt_name)})
    expected = {w for w in native if sum(w[:2]) == dotted}
    inputs = dict(base_sha256=parents["representative_sha256"], character_sha256=pins["su3-cochains.csv.gz"])
    totals, missing, seen = Counter(), {}, set()
    primitive = 0
    with ZipFile(data/archive_name) as archive:
        scope = json.loads(archive.read("level.json"))
        if (receipt["archive_sha256"] != pins[archive_name] or scope["inputs"] != inputs
                or scope["prime"] != 1000003 or scope["charge_scope"] != {"dotted_degree": dotted}
                or any((r["level"], r["colours"], r["charge_scope"], r["ordinary_charges"]) !=
                       (25, 3, scope["charge_scope"], len(expected)) for r in (receipt, scope))):
            raise ValueError("The independent review covers a different charge domain or parent basis")
        members = [r["member"] for r in scope["representatives"]]
        if (sorted(archive.namelist()) != sorted(["level.json", *members])
                or len(set(members)) != len(members) or len(members) != receipt["dominant_charges"]):
            raise ValueError("Repeated or missing dominant charge packet")
        for entry in scope["representatives"]:
            packet = json.loads(archive.read(entry["member"]))
            w = tuple(packet["weight"])
            orbit = {rename_weight(w, *s) for s in PERMUTATIONS}
            if (packet["colours"] != 3 or packet["inputs"] != inputs or w not in expected or seen & orbit
                    or sorted(orbit) != sorted(map(tuple, entry["orbit"])) or not orbit <= expected):
                raise ValueError("The native weight orbit differs")
            seen.update(orbit)
            by_parity, lengths = Counter(), set()
            for row in packet["nonzero_sectors"]:
                y, p = row["length"], row["parity"]
                h, product, translation, overlap = (row[k] for k in
                                                    ("dimension", "products", "translations", "intersection"))
                if (p != (-1)**y or (y,p) not in native[w] or y in lengths or h <= 0
                        or h != product+translation-overlap or not 0 <= overlap <= min(product, translation)):
                    raise ArithmeticError("Incompatible dressing dimensions")
                lengths.add(y)
                by_parity[p] += h
                totals.update({k: len(orbit)*row[k] for k in ("dimension","products","translations","intersection")})
            if "unreached_signed_index" in packet:
                missing[entry["member"]] = packet["unreached_signed_index"]
            for v in sorted(orbit):
                rectangular = branching(v).get(tuple(rectangle["diagram"]), 0) if sum(v) == rectangle["degree"] else 0
                count = parity_index(native[v], sum(v))
                if ([count[0]-by_parity[-1], count[1]-by_parity[1]] != [rectangular, 0]
                        or packet.get("unreached_signed_index", [0, 0]) != [rectangular, 0]):
                    raise ArithmeticError(("The exact cohomology and the rectangle leave a deficit", v))
                primitive += rectangular
                totals.update(nonzero=len(lengths), registered_blocks=len(native[v]))
    if (seen != expected or totals != receipt["dimensions"] or totals != scope["dimensions"]
            or missing != receipt.get("unreached_signed_indices", {}) or missing != scope.get("unreached_signed_indices", {})):
        raise ArithmeticError("The reassembled charge census disagrees with the independent determinants")
    if primitive != (rectangle["diagram_dimensions_by_level"]["25"] if dotted == 5 else 0):
        raise ArithmeticError("The signed index and the primitive character differ")
    return dict(charges=len(expected), dominant_charges=len(members), cohomology=totals["dimension"]+primitive,
                products=totals["products"], translations=totals["translations"], intersection=totals["intersection"],
                products_and_translations=totals["dimension"], primitive=primitive, fortuitous=primitive)


def calculate(data):
    sources = ("su3-cochains.csv.gz", "su3-level22-parents-review.json", "su3-level19-parents-review.json",
               "su3-level21-parents-review.json", "su3-level22-span.zip", "su3-level22-span-review.json",
               "su3-cartan-target-support.json", "su3-degree10-census.json", "su3-degree11-complete.json",
               "su3-pure-dotted-primitive.json", "su3-pure-dotted-primitive-review.json")
    pins = {k: digest(data/k) for k in sources}
    parents = read(data/"su3-level22-parents-review.json")
    nine = read(data/"su3-cartan-target-support.json")
    ten = read(data/"su3-degree10-census.json")
    eleven = read(data/"su3-degree11-complete.json")
    rectangle = read(data/"su3-pure-dotted-primitive.json")
    review = read(data/"su3-pure-dotted-primitive-review.json")
    if ((parents["colours"], parents["through"]) != (3,22)
            or parents["factors_sha256"] != read(data/"su3-level19-parents-review.json")["representative_sha256"]
            or parents["previous_sha256"] != read(data/"su3-level21-parents-review.json")["representative_sha256"]
            or parents["span_sha256"] != pins["su3-level22-span.zip"]
            or parents["review_sha256"] != pins["su3-level22-span-review.json"]
            or nine["by_degree"]["9"]["permanent_charges"] != 715
            or {tuple(r["diagram"]) for r in ten["degree_ten"]["detected"]} != set(partitions(10))
            or any(table["input_sha256"]["su3-cochains.csv.gz"] != pins["su3-cochains.csv.gz"] for table in (nine, ten))
            or eleven["input_sha256"]["su3-degree10-census.json"] != pins["su3-degree10-census.json"]
            or min(eleven["vanishing_through_level"].values()) < 25):
        raise ValueError("The complete lower cohomology, parents or page exclusions differ")
    if (review["certificate_sha256"] != pins["su3-pure-dotted-primitive.json"] or review["stable_cohomology"] != 0
            or review["cartan_coefficient"] != rectangle["cartan_coefficient"]
            or (rectangle["colours"], rectangle["degree"], rectangle["length"], rectangle["parity"]) != (3,10,7,-1)
            or rectangle["diagram"] != [5,5] or rectangle["translation_parent_negative"] != 0
            or rectangle["input_sha256"]["su3-degree10-census.json"] != pins["su3-degree10-census.json"]):
        raise ValueError("The length-seven primitive or its independent comparison differs")
    native = dimensions(data, 3, 25)
    results = {str(d): sector(data, d, word, native, parents, rectangle, pins) for d, word in ((5,"five"),(7,"seven"))}
    total = {k: sum(r[k] for r in results.values()) for k in results["5"]}
    return dict(colours=3, level=25, input_sha256=pins, by_dotted_degree=results, total=total)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.data)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The level-25 dressing quotient differs")
    print(result["total"])
