"""Compare the independent trace and Albert replays with every published second-component row."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from check_fibre import read_json
from incoming_matrix import FAMILIES, HERE, MIDDLE, source
from integer_frame import FIRST
from integral_solutions import FIRST_COMPONENT, read_array
from rational_image import resolved_terms


DATA = HERE / "data" / "integral"
KINDS = ("traces", "graphs")


def collect(directory):
    def read(stem):
        return read_json(directory / ("second-review-" + stem + ".json"))

    return {
        "middle": {kind: read("middle-" + kind) for kind in KINDS},
        "predecessors": {
            name: {kind: read(kind + "-" + name) for kind in KINDS}
            for name in FAMILIES if resolved_terms(name)[1]
        },
    }


def validate_recipes(recipes, reports, digest_key, digest, width):
    counts = {"traces": 0, "graphs": 0}
    for recipe in recipes:
        is_trace = "traces" in recipe or "same_trace" in recipe
        if is_trace == ("width" in recipe):
            raise ValueError("Native recipe has an ambiguous construction")
        counts["traces" if is_trace else "graphs"] += 1
    for kind, count in counts.items():
        report = reports[kind]
        if (report[digest_key] != digest or report["rows"] != count
                or report["entries"] != count * width):
            raise ValueError(f"The {kind} replay does not cover the full native table")
    return len(recipes) * width


def verify(receipts):
    original = read_json(FIRST_COMPONENT / "pairings.json")["families"]
    transported = read_json(DATA / "transport-4332.json")
    detector = read_json(DATA / "tests.json.gz")
    width = transported["columns"]
    if detector["first_seed"] != FIRST or detector["point_colour_columns"] != list(range(width)):
        raise ValueError("The second frame differs from its original point and colour order")
    if width != 43 * 52:
        raise ValueError("Incomplete native evaluations")
    middle = read_json(MIDDLE / "middle-4332.json.gz")["recipes"]
    digest = transported["sparse_middle_sha256"]
    if detector["table_sha256"] != digest or len(middle) != 1869:
        raise ValueError("Independent middle packet or seed table changed")
    read_array(DATA / "middle.i64.gz", len(middle), width, digest)
    checked_middle = validate_recipes(middle, receipts["middle"], "frame_sha256", digest, width)
    entries = structural_zeros = source_rows = 0
    for name in FAMILIES:
        path = source(name, HERE / "data")
        if sha256(path.read_bytes()).hexdigest() != original[name]["source_sha256"]:
            raise ValueError("Original predecessor changed in " + name)
        recipes = read_json(path)["recipes"]
        record = transported["families"][name]
        if len(recipes) != record["rows"] or record["verified_entries"] != len(recipes) * width:
            raise ValueError("Predecessor count changed in " + name)
        source_rows += len(recipes)
        digest = record["sparse_numerator_sha256"]
        if resolved_terms(name)[1]:
            read_array(DATA / (name + ".i64.gz"), len(recipes), width, digest)
            entries += validate_recipes(recipes, receipts["predecessors"][name],
                                        "numerator_sha256", digest, width)
        else:
            if digest != sha256(bytes(8 * len(recipes) * width)).hexdigest():
                raise ValueError("Zero flavour component has a nonzero transported row")
            structural_zeros += len(recipes)
    if source_rows != 10007 or entries + structural_zeros * width != source_rows * width:
        raise ArithmeticError("Predecessor inventory is incomplete")
    return {"middle_rows": len(middle), "middle_coordinates": checked_middle,
            "predecessors": source_rows, "rows_zero_by_flavour": structural_zeros,
            "reconstructed_predecessor_coordinates": entries,
            "all_predecessor_coordinates": source_rows * width}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replays", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    reference = DATA / "native-review.json"
    receipts = collect(args.replays) if args.replays else read_json(reference)["receipts"]
    packet = {"receipts": receipts, "review": verify(receipts)}
    if args.write:
        args.write.write_text(json.dumps(packet, indent=2) + "\n")
    elif packet != read_json(reference):
        raise ValueError("Independent reconstruction differs from the published review")
    print(json.dumps(packet["review"], indent=2))
