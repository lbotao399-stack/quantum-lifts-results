"""Append full native cubic graphs with one marked commutator to the scalar frame."""
import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

from trace_boundaries import HERE, NATIVE, assignment, generators, independent, parity
import gzip

CUBIC = HERE.parent / "f4_native_checkpoint_20261204/albert_bank/cubic.json"
CUBIC_HASH = "03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221"


def reduce(tensor, p):
    return tensor - p * np.floor(tensor / p)


def apply_axis(value, matrix, axis, p):
    front = np.moveaxis(value, axis, 0)
    result = reduce(matrix @ front.reshape(26, -1), p).reshape(front.shape)
    return np.moveaxis(result, 0, axis)


def corners(width, p):
    if sha256(CUBIC.read_bytes()).hexdigest() != CUBIC_HASH:
        raise ValueError("Native cubic changed")
    raw = json.loads(gzip.decompress(NATIVE.read_bytes()))
    metric = [[0]*26 for _ in range(26)]
    for i, j, v in raw["form"]:
        metric[i][j] = int(v)
    inverse = np.array([list(map(int, row)) for row in nmod_mat(metric, p).inv().tolist()],
                       dtype=np.float64)
    cubic = np.zeros((26,)*3)
    for i, j, k, v in json.loads(CUBIC.read_bytes())["cubic"]:
        cubic[i, j, k] = int(v) % p
    if width == 3:
        lower = cubic
    elif width == 4:
        half = cubic.reshape(26**2, 26)
        lower = reduce(reduce(half @ inverse, p) @ half.T, p).reshape((26,)*4)
    else:
        raise ValueError("Expected three or four arms")
    upper = lower
    for axis in range(width):
        upper = apply_axis(upper, inverse, axis, p)
    exchange = None
    if width == 4:
        crossed = lower.transpose(0, 2, 1, 3)
        for axis in (0, 1):
            crossed = apply_axis(crossed, inverse, axis, p)
        exchange = csr_matrix(crossed.reshape(676, 676))
    return lower, upper, exchange


def mark_columns(mark):
    return (4 if mark.startswith("four") else 3, mark.endswith("-one"))


def patterns(shape, width, size, seed, mark):
    rng = random.Random(seed)
    rows = tuple(map(int, shape))
    other = [sum(n >= column for n in rows) for column in range(1, rows[0] + 1)]
    height, mixed = mark_columns(mark)
    other.remove(height)
    if mixed:
        other.remove(1)
    other = tuple(other)
    result = []
    for left_count in range(1 if len(other) >= 3 else 0, len(other)):
        # Vary which columns follow the commutator on the left.
        for left_ids in sorted(set(tuple(sorted(v)) for v in combinations(other, left_count))):
            right_ids = list(other)
            for n in left_ids:
                right_ids.remove(n)
            def draw():
                return rng.randrange(width)
            def axes(heights):
                return [[draw() for _ in range(n)] for n in heights]
            left = []
            right = []
            remaining = height - (1 if mixed else 2)
            while len(left) < min(size, width**(remaining+sum(left_ids))):
                candidate = [[0, *(draw() for _ in range(remaining))], *axes(left_ids)]
                if candidate not in left:
                    left.append(candidate)
            while len(right) < size:
                candidate = axes(right_ids)
                if candidate not in right:
                    right.append(candidate)
                if len(right) == width**sum(right_ids):
                    break
            result.append({"left": left, "right": right})
    return result


def alt_column(value, matrices, axes, p):
    """Alternating all permutations using the sign of moving the last label."""
    size = len(axes)
    previous = {0: value}
    for pos, axis in enumerate(axes):
        current = {}
        for indices in combinations(range(size), pos + 1):
            mask = sum(1 << j for j in indices)
            total = np.zeros_like(value)
            for k, j in enumerate(indices):
                term = apply_axis(previous[mask ^ (1 << j)], matrices[j], axis, p)
                total += (-1)**(pos-k) * term
            current[mask] = reduce(total, p)
        previous = current
    return previous[(1 << size) - 1]


def evaluate_group(group, base, first, width, p, cross, mark, marked_values=None):
    lower, upper, exchange = base
    left_matrices = first.transpose(0, 2, 1)
    brackets = ({(i, j): reduce(first[i] @ first[j] - first[j] @ first[i], p).T
                 for i, j in combinations(range(4), 2)} if marked_values is None
                else {pair: value.T for pair, value in marked_values.items()})
    @cache
    def end(pattern):
        height, mixed = mark_columns(mark)
        axis, *rest = pattern
        value = np.zeros_like(lower)
        entries = ([(i, 0, -brackets[0, i]) for i in range(1, height)] if mixed else
                   [(i, j, brackets[i, j]) for i, j in combinations(range(height), 2)])
        for i, j, bracket in entries:
            first_node = apply_axis(lower, bracket, axis, p)
            leading = (i,) if mixed else (i, j)
            pending = [s for s in range(height) if s not in leading]
            for order in permutations(pending):
                term = first_node
                for label, arm in zip(order, rest, strict=True):
                    term = apply_axis(term, left_matrices[label], arm, p)
                value += parity(leading+order)*term
        return reduce(value, p)

    def half(pattern, left):
        value = end(tuple(pattern[0])) if left else upper
        for column in (pattern[1:] if left else pattern):
            value = alt_column(value, left_matrices if left else first, column, p)
        return value
    lv = np.array([half(pattern, True).ravel() for pattern in group["left"]])
    rv = [half(pattern, False) for pattern in group["right"]]
    end.cache_clear()
    left_blocks = [lv]
    if cross:
        left_blocks = []
        for pair in combinations(range(width), 2):
            block = []
            for values in lv:
                moved = np.moveaxis(values.reshape((26,)*width), pair, (0, 1))
                transformed = reduce(exchange.T @ moved.reshape(676, 676), p).reshape(moved.shape)
                block.append(np.moveaxis(transformed, (0, 1), pair).ravel())
            left_blocks.append(np.array(block))
    output = []
    for join in permutations(range(width)):
        joined = np.array([v.transpose(join).ravel() for v in rv])
        for block in left_blocks:
            output.extend(reduce(block @ joined.T, p).ravel().astype(np.int64))
    return output


def recipe_bank(groups, width, cross, mark):
    return [{"left": l, "right": r, "join": list(j), **({"cross": pair} if cross else {}),
             **({"mark": mark} if mark != "four" else {})}
            for g in groups for j in permutations(range(width))
            for pair in (list(combinations(range(width), 2)) if cross else [()])
            for l in g["left"] for r in g["right"]]


def run(trace, extensions, width, size, seed, cross, mark, out, checkpoint):
    shape = "".join(map(str, trace["ordinary_shape"]))
    p = trace["prime"]
    if 26**width * (p-1)**2 >= 2**53:
        raise ArithmeticError("Exact integer dot product bound exceeded")
    groups = patterns(shape, width, size, seed, mark)
    if cross and width != 4:
        raise ValueError("The crossed join requires a four-arm corner")
    recipes = recipe_bank(groups, width, cross, mark)
    base, matrices = corners(width, p), generators()
    frame = trace["point_seeds"]
    config = {"trace_frame": frame, "prime": p, "width": width, "size": size, "seed": seed,
              "shape": shape, "bank_hash": sha256(json.dumps(recipes).encode()).hexdigest()}
    if checkpoint.exists():
        temp = json.loads(checkpoint.read_bytes())
        if temp["config"] != config:
            raise ValueError("Checkpoint belongs to a different bank")
        columns = temp["columns"]
    else:
        columns = []
    for point in frame[len(columns):]:
        first = (assignment(point, matrices) % p).astype(np.float64)
        values = [int(v) for g in groups for v in evaluate_group(g, base, first, width, p, cross, mark)]
        if len(values) != len(recipes):
            raise ArithmeticError("Recipe and evaluation order disagree")
        columns.append(values)
        new = checkpoint.with_suffix(".tmp")
        new.write_text(json.dumps({"config": config, "columns": columns}, separators=(",", ":")))
        new.replace(checkpoint)
        if len(columns) % 10 == 0:
            print(f"{len(columns)}/{len(frame)} points", flush=True)
    previous = list(trace["rows"])
    for record in extensions:
        if (record["trace_frame"] != frame or record["prime"] != p or record["shape"] != shape
                or record["previous_rank"] != len(previous)):
            raise ValueError("Previous extension has a different native frame or basis")
        previous.extend(record["added_rows"])
    old = np.array(previous)
    added = np.array(columns).T
    all_rows = np.vstack([old, added])
    chosen = independent(all_rows, p)
    if chosen[:len(old)] != list(range(len(old))):
        raise ValueError("The original image certificate lost rank")
    index = [j - len(old) for j in chosen[len(old):]]
    columns = independent(all_rows[chosen].T, p)
    det = int(nmod_mat(all_rows[chosen][:, columns].tolist(), p).det())
    result = {**config, "candidate_count": len(recipes), "previous_rank": len(old),
              "rank_lower_bound": len(chosen), "additional_ids": index,
              "additional_recipes": [recipes[i] for i in index], "added_rows": added[index].tolist(),
              "selected_points": columns, "minor_determinant": det}
    out.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print({k: result[k] for k in ("shape", "width", "candidate_count", "previous_rank",
                                  "rank_lower_bound", "minor_determinant")}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--append", type=Path, action="append", default=[])
    parser.add_argument("--width", type=int, choices=(3, 4), default=3)
    parser.add_argument("--size", type=int, default=5)
    parser.add_argument("--seed", type=int, default=2026120568)
    parser.add_argument("--cross", action="store_true")
    parser.add_argument("--mark", choices=("four", "three", "four-one", "three-one"), default="four")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    args = parser.parse_args()
    run(json.loads(args.trace.read_bytes()), [json.loads(path.read_bytes()) for path in args.append],
        args.width, args.size, args.seed, args.cross, args.mark,
        args.out, args.checkpoint)
