"""Test spectator traces of the two marks with literal native Albert cubics."""
import argparse
import gzip
import json
from itertools import combinations_with_replacement
from pathlib import Path
import random

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

from graphs import graph_entries, move, open_slot
from traces import IncrementalRank, P, assignments, generators
from covariants import column_pattern, corners, tensor_columns
from literal_graphs import flags_with_holes


def cochains(mode, width, left, right, slots, bridge_arm):
    joins = [(0, 1, 2)] if width == 3 else [(0, 1, 2, 3), (0, 2, 1, 3), (0, 2, 3, 1)]
    if mode in ("bridge", "gram"):
        return [{"width": width, "left": left, "right": right, "join": join,
                 "product": mode, "slots": slots, "marked_arms": pair,
                 **({"bridge_arm": bridge_arm} if mode == "bridge" else {})}
                for join in joins for pair in combinations_with_replacement(range(width), 2)]
    return [{"width": width, "left": left, "right": right, "join": join,
             "product": mode, "slots": slots, **({"arm": arm} if arm is not None else {})}
            for join in joins for arm in (range(width) if mode == "test" else [None])]


def marked_word(first, second, fixed, native, exchange):
    forward = (first @ fixed % P) @ second
    reverse = (second @ fixed % P) @ first
    return np.asarray(native @ ((forward + exchange * reverse) % P).T.ravel()).astype(np.int64) % P


def entries(recipes, heights, low, up, fields, t, coords, native, exchange):
    spec = recipes[0]
    x = fields.astype(np.float64)
    t = t.astype(np.float64)
    identity = np.eye(26)
    rows = np.zeros((len(recipes), 52), dtype=np.int64)
    left_cache, right_cache = {}, {}
    for fixed, rest, phase in flags_with_holes(tuple(heights), tuple(spec["slots"])):
        for side, cache, tensor, action in (("left", left_cache, low, x.transpose(0, 2, 1)),
                                             ("right", right_cache, up, x)):
            key = tuple(rest[col] for col, axes in spec[side] if axes)
            if key not in cache:
                cache[key] = tensor_columns(tensor, spec[side], action, rest)
            if side == "left":
                lower = cache[key]
            else:
                upper = cache[key]
        mode = spec["product"]
        if mode in ("bridge", "gram"):
            placements = list(combinations_with_replacement(range(low.ndim), 2))
            joins = list(dict.fromkeys(tuple(r["join"]) for r in recipes))
            if mode == "gram":
                factor = int(np.trace(x[fixed[0]] @ x[fixed[1]])) % P
                rows += phase * factor * graph_entries(lower, upper, t, native, exchange, joins, placements)
            else:
                extra = x[fixed[0]]
                arm = spec["bridge_arm"]
                after = [move(move(upper, t, b), extra, arm) for b in range(low.ndim)]
                j = 0
                for perm in joins:
                    base = lower.transpose(perm)
                    before = [move(move(base, t.T, a), extra.T, arm) for a in range(low.ndim)]
                    for a, b in placements:
                        rows[j] += phase * (open_slot(base, after[b], a, native)
                                           + exchange * open_slot(before[a], upper, b, native))
                        j += 1
            continue
        if mode in ("test", "separated"):
            first = np.asarray(native @ x[fixed[0]].T.ravel()).astype(np.int64) % P
            if mode == "separated":
                second = np.asarray(native @ x[fixed[1]].T.ravel()).astype(np.int64) % P
                both = (first * (second @ coords) + exchange * second * (first @ coords)) % P
        else:
            before = x[fixed[0]] if fixed else identity
            after = x[fixed[1]] if len(fixed) == 2 else identity
            both = marked_word(before, after, t, native, exchange)
        for j, rec in enumerate(recipes):
            base = lower.transpose(rec["join"])
            if mode == "test":
                second = open_slot(base, upper, rec["arm"], native)
                value = (first * (second @ coords) + exchange * second * (first @ coords)) % P
            else:
                value = int(base.ravel() @ upper.ravel()) % P * both
            rows[j] += phase * value
    return rows % P


def run(args):
    packet = json.loads(gzip.decompress(args.initial.read_bytes()))
    direct = generators()
    native = csr_matrix(direct.reshape(52, -1))
    points = assignments(packet["seeds"], direct)
    width, heights = args.width, tuple(packet["heights"])
    low, up, _ = corners(width, P)
    rows = list(np.asarray(packet["rows"], dtype=np.uint16))
    rank = IncrementalRank(len(points)*52, args.library)
    for i in range(0, len(rows), 64):
        block = rows[i:i+64]
        if rank.add(block, range(len(block))) != len(block):
            raise ArithmeticError("Dependent native input")
    rng = random.Random(args.seed)
    holes = {"pair": 0, "pair1": 1, "pair2": 2, "test": 1, "separated": 2,
             "bridge": 1, "gram": 2}[args.mode]
    for k in range(args.count):
        order = list(range(len(heights)))
        rng.shuffle(order)
        cut = rng.randrange(len(order)+1)
        slots = rng.sample([i for i, height in enumerate(heights) for _ in range(height)], holes)
        if k < len(heights):
            order = list(range(len(heights)))
            cut = 1
            slots = [(k+i) % len(heights) for i in range(holes)]
        remaining = [h - slots.count(i) for i,h in enumerate(heights)]
        left = column_pattern(order[:cut], remaining, width, rng)
        right = column_pattern(order[cut:], remaining, width, rng)
        if k < len(heights):
            for _, axes in left + right:
                axes[:] = [j % width for j in range(len(axes))]
        bridge_arm = (k % width if k < len(heights) else rng.randrange(width)) if args.mode == "bridge" else None
        new = cochains(args.mode, width, left, right, slots, bridge_arm)
        frame = np.concatenate([entries(new, heights, low, up, *point, native, packet["exchange"])
                                for point in points], axis=1)
        if packet["exchange"] == -1:
            for j, (_, _, coeffs) in enumerate(points):
                if np.any(frame[:, j*52:(j+1)*52] @ coeffs % P):
                    raise ArithmeticError("The external marks have a nonzero alternating diagonal")
        before = len(rows)
        rank.add(frame, range(len(frame)))
        for j in rank.selected[before:]:
            rows.append(frame[j].astype(np.uint16))
            packet["recipes"].append(new[j])
        if (k+1) % 12 == 0:
            print(k+1, len(rows), flush=True)
        if len(rows) >= packet["dimension"]:
            break
    matrix = np.stack(rows)
    determinant = int(nmod_mat(matrix[:, rank.pivots].tolist(), P).det())
    if not determinant or len(rows) > packet["dimension"]:
        raise ArithmeticError("The exterior native minor failed")
    packet.update(rows=matrix.tolist(), pivots=rank.pivots, determinant=determinant)
    tmp = args.out.with_suffix(".tmp")
    tmp.write_bytes(gzip.compress(json.dumps(packet, separators=(",", ":")).encode(), mtime=0))
    tmp.replace(args.out)
    print(packet["shape"], packet["exchange"], len(rows), determinant, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--initial", type=Path, required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--width", type=int, choices=(3,4), required=True)
    ap.add_argument("--mode", choices=("test", "pair", "pair1", "pair2", "separated", "bridge", "gram"), required=True)
    ap.add_argument("--count", type=int, required=True)
    ap.add_argument("--seed", type=int, default=202612079107)
    ap.add_argument("--out", type=Path, required=True)
    run(ap.parse_args())
