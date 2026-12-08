"""Compare level-23 dressing minors with the native cohomology bounds at three colours."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, dimensions, rename_weight
from schur_characters import branching


def calculate(data):
    earlier = data / "su3-degree11-census.json"
    ten = data / "su3-degree10-census.json"
    counts = data / "su3-cochains.csv.gz"
    parent = data / "su3-level20-parents-review.json"
    old_parent = data / "su3-level19-parents-review.json"
    span = data / "su3-level23-span.zip"
    review = data / "su3-level23-span-review.json"
    old, previous, parents, checked = map(read, (earlier, ten, parent, review))
    if (old["colours"] != 3 or old["input_sha256"][ten.name] != digest(ten)
            or old["input_sha256"][counts.name] != digest(counts)
            or (parents["colours"], parents["through"]) != (3, 20)
            or parents["previous_sha256"] != read(old_parent)["representative_sha256"]
            or parents["span_sha256"] != digest(data / "su3-level20-span.zip")
            or parents["review_sha256"] != digest(data / "su3-level20-span-review.json")
            or parents["factors_sha256"] != read(data / "su3-through17-review.json")["sha256"]
            or any(previous["remaining_charge_arrows"]["23"].values())
            or (checked["colours"], checked["level"], checked["archive_sha256"]) != (3, 23, digest(span))):
        raise ValueError("The parent classes, rank certificates or page bounds differ")
    degree_ten = previous["degree_ten"]
    if len(degree_ten["detected"]) != degree_ten["diagram_count"]:
        raise ValueError("The preceding Taylor degree is incomplete")
    if (old["degree_eleven_permanent_lower"] < old["previous_degree_eleven_lower"]
            or old["full_window_permanent_lower"] != previous["full_window_permanent_lower"]
                - old["previous_degree_eleven_lower"] + old["degree_eleven_permanent_lower"]):
        raise ArithmeticError("The previous window bound does not separate the detected degree-eleven diagrams")
    detected = {tuple(r["diagram"]): r["positive"] + r["negative"] for r in old["detected"]}
    native = dimensions(data, 3, 23)
    seen = set()
    totals, exact, lower, projected = (Counter() for _ in range(4))
    pins = dict(base_sha256=parents["representative_sha256"], character_sha256=digest(counts))
    with ZipFile(span) as z:
        manifest = json.loads(z.read("level.json"))
        if (manifest["colours"], manifest["level"], manifest["inputs"]) != (3, 23, pins):
            raise ValueError("The dressing and parent archives differ")
        for entry in manifest["representatives"]:
            packet = json.loads(z.read(entry["member"]))
            w = tuple(packet["weight"])
            orbit = {rename_weight(w, *s) for s in PERMUTATIONS}
            if (orbit & seen or set(map(tuple, entry["orbit"])) != orbit or packet["inputs"] != pins
                    or len(entry["orbit"]) != len(orbit) or any(native[v] != native[w] for v in orbit)):
                raise ValueError("Incorrect dressing orbit")
            seen.update(orbit)
            counts_by_parity = Counter()
            for row in packet["nonzero_sectors"]:
                h, p, t, i = (row[k] for k in ("dimension", "products", "translations", "intersection"))
                if (not 0 <= i <= min(p, t) or h != p+t-i or row["parity"] != (-1)**row["length"]
                        or not 0 < row["determinant"] < manifest["prime"]):
                    raise ArithmeticError("Incorrect projected dressing rank")
                counts_by_parity[row["parity"]] += h
                projected.update(dimension=len(orbit)*h, products=len(orbit)*p,
                                 translations=len(orbit)*t, intersection=len(orbit)*i)
            for p in (-1, 1):
                index = sum(p*(-1)**y*f for (y, c), (_, f) in native[w].items() if c == p)
                if counts_by_parity[p] != index:
                    raise ArithmeticError("The computed lower bound differs from the signed character")
            h = counts_by_parity.total()
            q = sum(w)
            if q <= 10:
                known, complete = h, True
            elif q == 11 and sum(w[:2]) == 1:
                mult = branching(w)
                known = sum(m*detected[s] for s, m in mult.items() if s in detected)
                complete = mult.keys() <= detected.keys()
            else:
                raise ValueError("Charge outside physical level 23")
            if known > h or (complete and known != h):
                raise ArithmeticError("Inconsistent cohomology bounds")
            for target in (totals, exact if complete else lower):
                target.update(charges=len(orbit), previous=len(orbit)*known, classes=len(orbit)*h)
    prior = old["physical"]["23"]
    if (seen != set(native) or totals["charges"] != prior["registered_charges"]
            or exact["charges"] != prior["complete_charges"] or totals["previous"] != prior["permanent_lower"]
            or any(v != checked["dimensions"][k] for k, v in projected.items())):
        raise ArithmeticError("The independent native and dressing partitions differ")
    gain = totals["classes"] - totals["previous"]
    return dict(colours=3, level=23, exact=dict(exact), lower_bound_only=dict(lower),
                evaluated_images=dict(projected), increase=gain,
                through_level23_lower=previous["level22"]["cumulative_permanent"] + totals["classes"],
                full_window_lower=old["full_window_permanent_lower"] + gain,
                input_sha256={p.name:digest(p) for p in (earlier, ten, parent, old_parent, counts, span, review)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    payload = (json.dumps(calculate(args.data), indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify:
        if args.verify.read_bytes() != payload:
            raise ArithmeticError("The level-23 dressing certificate differs")
    else:
        print(payload.decode(), end="")
