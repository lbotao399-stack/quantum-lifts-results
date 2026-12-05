"""Transport the published native matrix to the sparse integral evaluation frame."""
import argparse
import gzip
import json
from pathlib import Path
from hashlib import sha256

import numpy as np

from incoming_matrix import FAMILIES, HERE, MIDDLE, matrix
from integral_solutions import FIRST_COMPONENT, read_array
from rational_image import resolved_terms
from rational_separator import evaluation_table


def transport(component, sparse_middle, points, second, frame_dir):
    ranks = json.loads((HERE / "data" / "incoming-ranks.json").read_bytes())
    first_info = json.loads((FIRST_COMPONENT / "pairings.json").read_bytes())
    shape = ("4431", "4332")[component]
    source = json.loads(gzip.decompress((MIDDLE / f"middle-{shape}.json.gz").read_bytes()))
    coords = np.array(source["pivots"])
    old = matrix(4 * np.asarray(source["rows"], dtype=np.int64)[:, coords] % 1009)
    if component == 0:
        new = read_array(FIRST_COMPONENT / "middle.i64.gz", 1851, 1851, first_info["middle_frame_sha256"])
    elif sparse_middle.is_file():
        new = read_array(sparse_middle, len(coords), points*52)
    else:
        new = evaluation_table(sparse_middle, points, shape)
    subset = None
    if frame_dir:
        frame = json.loads((frame_dir / "frame.json").read_bytes())
        subset = frame[("first_indices", "second_point_colour_indices")[component]]
        new = new[:, subset]
    new_residues = matrix(new % 1009)
    transformation = old.solve(new_residues)
    if old * transformation != new_residues:
        raise ArithmeticError("The independent native middle basis transport failed")
    result = {"shape": shape, "sparse_middle_sha256": sha256(new.astype("<i8").tobytes()).hexdigest(),
              "sparse_middle_rank_mod_1009": new_residues.rank(), "columns": new.shape[1], "families": {}}
    for family in FAMILIES:
        info = first_info["families"][family]
        n = info["rows"]
        raw = gzip.decompress((HERE / "data" / "incoming" / (family + ".u16.gz")).read_bytes())
        if sha256(raw).hexdigest() != ranks["families"][family]["coordinates_sha256"]:
            raise ArithmeticError("Original native matrix changed in " + family)
        original = np.frombuffer(raw, dtype="<u2").reshape(n, 3720)
        original = original[:, :1851] if component == 0 else original[:, 1851:]
        if component == 0 and "numerator_sha256" in info:
            values = read_array(FIRST_COMPONENT / (family + ".i64.gz"), n, 1851, info["numerator_sha256"])
            if subset is not None:
                values = values[:, subset]
        elif component == 1 and resolved_terms(family)[1]:
            if frame_dir:
                values = read_array(frame_dir / (family + ".i64.gz"), n, len(subset), frame["second_sha256"][family])
            else:
                values = read_array(second / (family + ".i64.gz"), n, points*52)
        else:
            values = np.zeros((n, new.shape[1]), dtype=np.int64)
        for start in range(0, n, 128):
            positive = matrix(original[start:start+128]) * transformation
            if positive != matrix(values[start:start+128] % 1009):
                raise ArithmeticError(("A transported native coordinate disagrees", family, start, component))
        result["families"][family] = {"rows": n, "verified_entries": values.size,
                                      "sparse_numerator_sha256": sha256(values.astype("<i8").tobytes()).hexdigest()}
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--component", type=int, choices=(0, 1), required=True)
    ap.add_argument("--sparse-middle", type=Path)
    ap.add_argument("--second", type=Path)
    ap.add_argument("--points", type=int, default=43)
    ap.add_argument("--frame", type=Path)
    ap.add_argument("--write", type=Path, required=True)
    args = ap.parse_args()
    if args.component == 1 and (args.sparse_middle is None or (args.second is None and args.frame is None)):
        ap.error("The second component needs its sparse middle table and the integral image directory")
    receipt = transport(args.component, args.sparse_middle, args.points, args.second, args.frame)
    args.write.write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt["shape"], receipt["sparse_middle_rank_mod_1009"],
          sum(v["verified_entries"] for v in receipt["families"].values()))
