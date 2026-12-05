"""Check the two original-coordinate minors, their common frame, and the exact-action replays."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from middle_action import HERE, SEED
from middle_polarization import check_identity, substitutions

P = 1009


def checks(data, replays=None):
    path = data / "middle-action.json.gz"
    raw = path.read_bytes()
    actual = json.loads(gzip.decompress(raw))
    receipt = {"exact_action_sha256": sha256(raw).hexdigest(), "seed": SEED, "sectors": {}}
    old_marks = set()
    det = 1
    if set(actual) != {"4431", "4332"}:
        raise ArithmeticError("Missing or duplicated native middle sector")
    prior = None if replays is not None else json.loads((data / "middle-independent.json").read_bytes())
    for shape, dim in (("4431", 1851), ("4332", 1869)):
        packet = data / ("middle-"+shape+".json.gz")
        buf = packet.read_bytes()
        bank = json.loads(gzip.decompress(buf))
        rule = check_identity(shape, substitutions(shape))
        mark = tuple(rule["leading_mark"])
        top = [list(range(sum(int(v)>i for v in shape))) for i in range(int(shape[0]))]
        if [(c, cols) for c, pair, cols in rule["terms"] if tuple(pair) == mark] != [(rule["leading_coefficient"], top)]:
            raise ArithmeticError("Wrong highest marked coordinate")
        if any(tuple(pair) in old_marks for _, pair, _ in rule["terms"]):
            raise ArithmeticError("The two native source frames do not form a triangular block")
        old_marks.add(mark)
        table = np.array(bank["rows"], dtype=np.uint16)
        cols = bank["pivots"]
        if (bank["shape"] != shape or bank["prime"] != P or bank["character"] != dim
                or len(bank["recipes"]) != dim or len(set(cols)) != dim or len(cols) != dim
                or table.shape != (dim, len(bank["seeds"])*52) or np.max(table) >= P):
            raise ArithmeticError("Incorrect native middle coordinates")
        original = np.ascontiguousarray(table[:, cols])
        minor = int(nmod_mat(dim, dim, memoryview(original.ravel()), P).det())
        if not minor or minor != bank["determinant"]:
            raise ArithmeticError("Original colour-evaluation minor failed")
        det = det * minor * pow(rule["leading_coefficient"], dim, P) % P
        if len(actual[shape]) != dim or any(len(row) != 2 for row in actual[shape]):
            raise ArithmeticError("The common integral evaluation does not cover the native basis")
        totals = [sum(bool(Fraction(row[j])) for row in actual[shape]) for j in (0,1)]
        groups = {}
        pin = sha256(buf).hexdigest()
        for kind in ("traces", "graphs"):
            ids = [i for i, row in enumerate(bank["recipes"]) if ("traces" in row) == (kind == "traces")]
            if replays is not None:
                source = json.loads((replays/f"middle-{shape}-review-{kind}.json").read_bytes())
                evaluations = json.loads((replays/f"middle-{shape}-action-{kind}.json").read_bytes())
                if (evaluations["packet_sha256"] != pin or evaluations["seed"] != SEED or
                        set(evaluations["entries"]) != set(map(str, ids)) or
                        any(evaluations["entries"][str(i)] != actual[shape][i] for i in ids)):
                    raise ArithmeticError("Exact rational action reconstruction failed")
                independent = json.loads((replays/f"middle-{shape}-polar-{kind}.json").read_bytes())
            else:
                source, independent = (prior["sectors"][shape]["reconstruction"][kind][k]
                                       for k in ("source", "polarized"))
            if (source["packet_sha256"] != pin or source["rows"] != len(ids) or source["kind"] != kind
                    or source["entries"] != len(ids)*table.shape[1] or source["determinant"] != minor
                    or independent != {"shape": shape, "kind": kind, "rows": len(ids),
                                       "flavour_substitutions": 39 if shape=="4431" else 3,
                                       "source_and_action_entries": 2*len(ids), "prime": P}):
                raise ArithmeticError("Incomplete independent source or classical-action reconstruction")
            groups[kind] = {"source": source, "polarized": independent}
        receipt["sectors"][shape] = {"dimension": dim, "native_minor": minor, "leading_pair": mark,
                                     "leading_coefficient": rule["leading_coefficient"],
                                     "nonzero_source_values": totals[0], "nonzero_Q0_values": totals[1],
                                     "reconstruction": groups}
    if det != 102:
        raise ArithmeticError("The complete native middle-frame determinant changed")
    receipt.update(middle_dimension=3720, common_minor_mod_1009=det,
                   reconstructed_native_entries=sum(
                       z["source"]["entries"] for b in receipt["sectors"].values() for z in b["reconstruction"].values()),
                   independent_source_and_Q0_values=2*3720)
    return json.loads(json.dumps(receipt))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE/"data")
    ap.add_argument("--replays", type=Path)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    result = checks(args.data, args.replays)
    if args.write:
        if not args.replays:
            ap.error("Writing a receipt requires the fresh source and action replays")
        args.write.write_text(json.dumps(result, indent=2)+"\n")
    elif result != json.loads((args.data/"middle-independent.json").read_bytes()):
        raise ArithmeticError("The published middle receipt changed")
    print(json.dumps({k: v for k,v in result.items() if k != "sectors"}))
