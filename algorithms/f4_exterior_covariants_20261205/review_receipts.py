"""Check that both native reconstructions cover every integral obstruction coordinate."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from incoming_matrix import HERE, MIDDLE, FAMILIES, source
from rational_image import resolved_terms


def collect(directory, report):
    receipts = {"middle": {}, "predecessors": {}}
    for kind in ("traces", "graphs"):
        receipts["middle"][kind] = json.loads((directory / f"review-middle-{kind}.json").read_bytes())
    for family, info in report["families"].items():
        if "numerator_sha256" in info:
            receipts["predecessors"][family] = {
                kind: json.loads((directory / f"review-{kind}-{family}.json").read_bytes())
                for kind in ("traces", "graphs")}
    return receipts


def check(folder, receipts):
    report = json.loads((folder / "pairings.json").read_bytes())
    bank = json.loads(gzip.decompress((MIDDLE / "middle-4431.json.gz").read_bytes()))
    for kind in ("traces", "graphs"):
        count = sum(("traces" in row) == (kind == "traces") for row in bank["recipes"])
        item = receipts["middle"][kind]
        if (item["kind"] != kind or item["frame_sha256"] != report["middle_frame_sha256"]
                or item["rows"] != count or item["entries"] != 1851*count):
            raise ArithmeticError(("Incomplete independent middle reconstruction", kind))
    exact_entries = 0
    for name in FAMILIES:
        record = report["families"][name]
        raw = source(name, HERE / "data").read_bytes()
        if sha256(raw).hexdigest() != record["source_sha256"]:
            raise ArithmeticError("The original basis changed in " + name)
        recipes = json.loads(gzip.decompress(raw))["recipes"]
        if len(recipes) != record["rows"]:
            raise ArithmeticError("Incorrect original row count for " + name)
        if not resolved_terms(name)[0]:
            if record.get("identically_zero_rows") != len(recipes):
                raise ArithmeticError("Uncertified vanishing component in " + name)
            continue
        for kind in ("traces", "graphs"):
            count = sum(("width" in row) == (kind == "graphs") for row in recipes)
            item = receipts["predecessors"][name][kind]
            if item["numerator_sha256"] != record["numerator_sha256"] or item["rows"] != count or item["entries"] != 1851*count:
                raise ArithmeticError(("Incomplete independent predecessor reconstruction", name, kind, item["rows"], count))
            exact_entries += item["entries"]
    if exact_entries != 15180051 or report["exact_zero_by_flavour"] != 1806:
        raise ArithmeticError("Incomplete native coverage")
    # These two pure first-component images can also be compared over Q directly.
    sample = []
    for name, i in (("442-alt", 72), ("433-sym", 57)):
        if resolved_terms(name)[1]:
            raise ArithmeticError("The sample relation also has a second component")
        raw = gzip.decompress((folder / (name + ".i64.gz")).read_bytes())
        sample.append(np.frombuffer(raw, dtype="<i8").reshape(-1, 1851)[i])
    if int(sample[0][0]) != -4170528 or not np.array_equal(sample[0], -sample[1]):
        raise ArithmeticError("The two-term native homogeneous solution failed")
    return {"independent_middle_coordinates": 1851**2, "independent_predecessor_coordinates": exact_entries,
            "sample_homogeneous_rows": [3152, 2533], "sample_homogeneous_coefficients": [1, 1],
            "sample_zero_coordinates": len(sample[0])}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE / "data" / "rational")
    ap.add_argument("--replays", type=Path)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    if args.replays:
        receipts = collect(args.replays, json.loads((args.data / "pairings.json").read_bytes()))
    else:
        receipts = json.loads((args.data / "native-review.json").read_bytes())["receipts"]
    result = {"receipts": receipts, "review": check(args.data, receipts)}
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads((args.data / "native-review.json").read_bytes()):
        raise ArithmeticError("The native review records have changed")
    print(result["review"])
