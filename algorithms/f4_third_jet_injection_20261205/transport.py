"""Realize every source-frame coordinate as an exact evaluation on the incoming Q0 images."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import random

import numpy as np
from flint import fmpq_mat, nmod_mat

from coupling import highest
from jacobi import calculate
from verify import ADJOINT

HERE = Path(__file__).resolve().parent
P = 1009


def transported(folder):
    by_seed = defaultdict(list)
    digest_inputs = {}
    joint = 1
    totals = []
    shapes = [(4, 3, 3, 1), (3, 3, 3, 2)]
    triples = tuple(combinations(range(4), 3))
    earlier_marks = set()
    for shape in shapes:
        short = "".join(map(str, shape))
        raw = (folder / ("third-" + short + ".json.gz")).read_bytes()
        digest_inputs[short] = sha256(raw).hexdigest()
        packet = json.loads(gzip.decompress(raw))
        rule = highest(shape, 3)
        leading = tuple(rule["leading_mark"])
        top = [list(range(sum(n > i for n in shape))) for i in range(shape[0])]
        at_top = [(c, cols) for c, mark, cols in rule["terms"] if tuple(mark) == leading]
        if at_top != [(rule["leading_coefficient"], top)] or any(
                tuple(mark) in earlier_marks for c, mark, cols in rule["terms"]):
            raise ArithmeticError("The selected highest-coordinate frame is not triangular")
        earlier_marks.add(leading)
        n = len(packet["recipes"])
        if n != packet["character"] or n != {"4331": 670, "3332": 234}[short]:
            raise ArithmeticError("Incomplete third-jet source")
        rows = np.array(packet["rows"], dtype=np.uint16)
        cols = packet["pivots"]
        determinant = int(nmod_mat(rows[:, cols].tolist(), P).det())
        if determinant != packet["determinant"] or not determinant:
            raise ArithmeticError("The native covariant determinant failed")
        joint = joint * pow(rule["leading_coefficient"], n, P) * determinant % P
        for col in cols:
            point, colour = divmod(col, 52)
            by_seed[packet["seeds"][point]].append(52*triples.index(leading) + colour)
        totals.append(n)
    raw = ADJOINT.read_bytes()
    if sha256(raw).hexdigest() != "73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("The independent native adjoint data changed")
    adj = json.loads(gzip.decompress(raw))["scientific"]["matrices"]
    structure = np.zeros((52, 52, 52), dtype=np.int64)
    for i, entries in enumerate(adj):
        for out, inp, num, den in entries:
            if den != 1:
                raise ArithmeticError("Nonintegral native Lie basis")
            structure[i, out, inp] = num
    pairs = tuple(combinations(range(4), 2))
    records = []
    for seed, ids in sorted(by_seed.items()):
        native = calculate(seed)
        if native["rank"] != 208 or len(set(ids)) != len(ids):
            raise ArithmeticError("The native third-jet lift is not invertible in the selected coordinates")
        matrix = np.array(native["native_matrix"])
        rng = random.Random(seed)
        x = np.array([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)])
        operators = (x @ structure.reshape(52, -1)).reshape(4, 52, 52)
        independent = np.zeros((4, 52, 6, 52), dtype=np.int64)
        for j, triple in enumerate(triples):
            for k, letter in enumerate(triple):
                omitted = triple[:k] + triple[k+1:]
                independent[j, :, pairs.index(omitted), :] = (-1)**k * operators[letter]
        if not np.array_equal(independent.reshape(208, 312), matrix):
            raise ArithmeticError("The two native Jacobi matrices differ")
        square = fmpq_mat(matrix[:, native["target_columns"]].tolist())
        rhs = fmpq_mat([[int(i == col) for col in ids] for i in range(208)])
        lift = square.solve(rhs, algorithm="dixon")
        if square * lift != rhs:
            raise ArithmeticError("A native second-jet assignment does not reproduce its third-jet coordinate")
        h = sha256()
        for entry in lift.entries():
            h.update((str(entry) + "\n").encode())
        records.append({"seed": seed, "target_pivots": native["target_columns"], "third_coordinates": ids,
                        "square_determinant_mod_1009": native["determinant"],
                        "exact_lift_coefficients_sha256": h.hexdigest()})
    checks = sum(208 * len(row["third_coordinates"]) for row in records)
    if joint != 794 or totals != [670, 234] or checks != 208 * 904:
        raise ArithmeticError("Incorrect full source or image frame")
    return {"source_sha256": digest_inputs, "dimensions": totals, "points": len(records),
            "simultaneous_native_jacobi_entries_checked": len(records)*208*312,
            "rational_lift_coordinates_checked": checks, "common_minor_mod_1009": joint,
            "source_dimension": sum(totals), "image_dimension": sum(totals), "assignments": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    out = transported(args.data)
    if args.write:
        args.write.write_bytes(gzip.compress(json.dumps(out, separators=(",", ":")).encode(), mtime=0))
    elif out != json.loads(gzip.decompress((args.data / "third-transport.json.gz").read_bytes())):
        raise ArithmeticError("The published native transport certificate changed")
    print(json.dumps({k: v for k, v in out.items() if k != "assignments"}))
