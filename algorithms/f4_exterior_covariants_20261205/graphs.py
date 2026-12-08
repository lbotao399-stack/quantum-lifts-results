"""Insert two independent native colour variables into complete Albert contractions."""
import argparse
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import random

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

from traces import IncrementalRank, P, assignments, generators
from covariants import column_pattern, corners, tensor_columns


def move(tensor, matrix, arm):
    front = np.moveaxis(tensor, arm, 0)
    acted = (matrix @ front.reshape(26, -1)) % P
    return np.moveaxis(acted.reshape(front.shape), 0, arm)


def open_slot(left, right, arm, native):
    a = np.moveaxis(left, arm, 0).reshape(26, -1)
    b = np.moveaxis(right, arm, 0).reshape(26, -1)
    dual = (a @ b.T) % P
    return np.asarray(native @ dual.ravel()).astype(np.int64) % P


def graph_entries(lower, upper, t, native, exchange, joins, placements):
    width = lower.ndim
    right = [move(upper, t, arm) for arm in range(width)]
    values = []
    for join in joins:
        base = lower.transpose(join)
        left = [move(base, t.T, arm) for arm in range(width)]
        for a, b in placements:
            forward = open_slot(base, right[b], a, native)
            reverse = open_slot(left[a], upper, b, native)
            values.append((forward + exchange * reverse) % P)
    return np.stack(values)


def run(args):
    data = json.loads(gzip.decompress(args.initial.read_bytes()))
    native = generators()
    sparse = csr_matrix(native.reshape(52, 676))
    points = assignments(data["seeds"], native)
    width, heights = args.width, data["heights"]
    lower, upper, _ = corners(width, P)
    joins = [(0, 1, 2)] if width == 3 else [(0, 1, 2, 3), (0, 2, 1, 3), (0, 2, 3, 1)]
    placements = list(combinations_with_replacement(range(width), 2))
    rows = list(np.array(data["rows"], dtype=np.uint16))
    recipes = data["recipes"]
    rank = IncrementalRank(len(points)*52, args.library)
    for j in range(0, len(rows), 64):
        block = rows[j:j+64]
        if rank.add(block, range(len(block))) != len(block):
            raise ArithmeticError("The native input rows lost rank")
    rng = random.Random(args.seed)
    for k in range(args.count):
        columns = list(range(len(heights)))
        rng.shuffle(columns)
        cut = rng.randrange(len(columns) + 1)
        left = column_pattern(columns[:cut], heights, width, rng)
        right = column_pattern(columns[cut:], heights, width, rng)
        names = [{"width": width, "left": left, "right": right, "join": j, "marked_arms": ab}
                 for j in joins for ab in placements]
        frame = []
        for x, t, coeffs in points:
            x = x.astype(float)
            l = tensor_columns(lower, left, x.transpose(0, 2, 1))
            r = tensor_columns(upper, right, x)
            block = graph_entries(l, r, t.astype(float), sparse, data["exchange"], joins, placements)
            if data["exchange"] == -1 and np.any(block @ coeffs % P):
                raise ArithmeticError("The graph has a nonzero alternating diagonal")
            frame.append(block)
        block = np.concatenate(frame, axis=1)
        at = len(rank.pivots)
        rank.add(block, range(len(block)))
        for i in rank.selected[at:]:
            rows.append(block[i].astype(np.uint16))
            recipes.append(names[i])
        if (k+1) % 10 == 0:
            print(k+1, len(rows), flush=True)
        if len(rows) >= data["dimension"]:
            break
    mat = np.stack(rows)
    det = int(nmod_mat(mat[:, rank.pivots].tolist(), P).det())
    if not det or len(rows) > data["dimension"]:
        raise ArithmeticError("The marked Albert frame violates its dimension or determinant")
    data.update(recipes=recipes, rows=mat.tolist(), pivots=rank.pivots, determinant=det)
    args.out.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    print(data["shape"], data["exchange"], len(rows), det, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--initial", type=Path, required=True)
    ap.add_argument("--width", type=int, choices=(3, 4), required=True)
    ap.add_argument("--count", type=int, required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=202612079105)
    ap.add_argument("--out", type=Path, required=True)
    run(ap.parse_args())
