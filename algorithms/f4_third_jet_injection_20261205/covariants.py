"""Build native Lie-algebra covariants linear in one test variable at first-jet degree eleven."""
import argparse
import gzip
from itertools import combinations
import json
from pathlib import Path
import random
import sys

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
SCALAR = HERE.parent / "f4_scalar_product_fate_20261205"
sys.path[:0] = [str(SCALAR / "degree13"), str(SCALAR),
                str(HERE.parent / "f4_complete_source_20261205")]
from characters import partitions
from cubic_boundaries import alt_column, corners
from incremental_rank import IncrementalRank
from trace_bank import P, Words, assignment, flags, generators, raw_code, trace_product

SHAPES = {
    "4331": ((4, 3, 3, 1), 670, 22), "3332": ((4, 4, 3), 234, 12),
    "4431": ((4, 3, 3, 2), 1851, 46), "4332": ((4, 4, 3, 1), 1869, 46),
}
FIRST_SEED = 20261207300


class TraceGroup:
    """The test variable is first in one trace. The other traces are scalar factors."""

    def __init__(self, recipes, heights):
        labels, signs = flags(heights)
        terms = []
        for tail, spectators in recipes:
            phase = signs.copy()
            word = raw_code(tail, labels)
            rear = raw_code(tail[::-1], labels)
            if (len(tail) + 1) % 2:
                phase *= np.sign(rear.astype(np.int32) - word.astype(np.int32))
            terms.append(trace_product(spectators, labels, phase, np.minimum(word, rear)))
        keys = np.unique(np.concatenate([k for k, c in terms]))
        rr = np.concatenate([np.full(len(k), i, dtype=np.int32) for i, (k, c) in enumerate(terms)])
        cc = np.concatenate([np.searchsorted(keys, k) for k, c in terms])
        vv = np.concatenate([c for k, c in terms]).astype(np.int64)
        self.matrix = csr_matrix((vv, (rr, cc)), shape=(len(recipes), len(keys)))
        tail, spectators = recipes[0]
        self.empty = not len(keys)
        if self.empty:
            return
        def unpack(length):
            nonlocal keys
            flag = 1 << (2 * length)
            result = flag + (keys & (flag - 1))
            keys = keys >> (2 * length)
            return result
        factors = [unpack(n) for n in reversed(sorted(map(len, spectators)))]
        self.closed = Words(np.concatenate(factors)) if factors else None
        self.factor_ids = [np.searchsorted(self.closed.words, f) for f in factors]
        opened = unpack(len(tail))
        self.opened = Words(opened)
        self.tail_ids = np.searchsorted(self.opened.words, opened)
        if np.any(keys):
            raise ArithmeticError("Incorrect trace-word unpacking")

    def evaluate(self, fields, sparse_native):
        if self.empty:
            return np.zeros((self.matrix.shape[0], 52), dtype=np.int64)
        opened = self.opened.open_colours(fields, sparse_native)
        factors = np.ones(len(self.tail_ids), dtype=np.int64)
        if self.closed:
            values = self.closed.evaluate(fields)
            for ids in self.factor_ids:
                factors = factors * values[ids] % P
        return self.matrix @ (opened[self.tail_ids] * factors[:, None] % P) % P


def trace_groups(count, connected_only, rng, degree):
    for partition in partitions(degree + 1, 2):
        if connected_only and len(partition) != 1:
            continue
        for marked in sorted(set(partition)):
            spectators = list(partition)
            spectators.remove(marked)
            for start in range(0, count, 64):
                result = []
                for _ in range(start, min(count, start + 64)):
                    slots = list(range(degree))
                    rng.shuffle(slots)
                    pos = marked - 1
                    words = []
                    for length in spectators:
                        words.append(slots[pos:pos + length])
                        pos += length
                    result.append([slots[:marked - 1], words])
                yield result


def column_pattern(columns, heights, width, rng):
    order = list(columns)
    rng.shuffle(order)
    return [[col, [rng.randrange(width) for _ in range(heights[col])]] for col in order]


def tensor_columns(tensor, pattern, fields):
    value = tensor
    for col, axes in pattern:
        value = alt_column(value, fields[:len(axes)], axes, P)
    return value


def graph_rows(left, right, width, sparse_native):
    joins = [(0, 1, 2)] if width == 3 else [(0, 1, 2, 3), (0, 2, 1, 3), (0, 2, 3, 1)]
    rows = []
    for order in joins:
        for arm in range(width):
            lower = np.moveaxis(left.transpose(order), arm, 0).reshape(26, -1)
            upper = np.moveaxis(right, arm, 0).reshape(26, -1)
            # Form the coefficient of T_ab before inserting any of the 52 generators.
            dual = (lower @ upper.T) % P
            rows.append(np.asarray(sparse_native @ dual.ravel()).astype(np.int64) % P)
    return np.stack(rows)


def attach_exchange(tensor, pair, exchange):
    moved = np.moveaxis(tensor, pair, (0, 1))
    value = exchange @ moved.reshape(676, 676)
    return np.moveaxis((value % P).reshape(moved.shape), (0, 1), pair)


def build(args):
    heights, dimension, point_count = SHAPES[args.shape]
    native = generators()
    sparse = csr_matrix(native.reshape(52, 676))
    seeds = list(range(FIRST_SEED, FIRST_SEED + point_count))
    fields = [(assignment(s, native) % P).astype(np.float64) for s in seeds]
    rng = random.Random(args.seed)
    rank = IncrementalRank(52 * point_count, args.library)
    rows, recipes = [], []
    def add(block, names):
        before = len(rank.selected)
        rank.add(block, range(len(block)))
        for i in rank.selected[before:]:
            rows.append(block[i].astype(np.uint16))
            recipes.append(names[i])
        if len(rows) > dimension:
            raise ArithmeticError("The native invariant rank exceeds its exact character")
    def save():
        if not rows:
            raise ArithmeticError("Empty source bank")
        matrix = np.stack(rows)
        det = int(nmod_mat(matrix[:, rank.pivots].tolist(), P).det())
        if not det:
            raise ArithmeticError("The selected original-coordinate determinant vanishes")
        data = {"shape": args.shape, "heights": heights, "character": dimension, "seeds": seeds,
                "prime": P, "recipes": recipes, "pivots": rank.pivots, "determinant": det,
                "rows": matrix.tolist()}
        temporary = args.out.with_suffix(".tmp")
        temporary.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
        temporary.replace(args.out)
        print(args.shape, len(rows), det, flush=True)
    if args.initial:
        old = json.loads(gzip.decompress(args.initial.read_bytes()))
        if (old["shape"] != args.shape or old["seeds"] != seeds or old["prime"] != P
                or old["heights"] != list(heights)):
            raise ValueError("Initial cochains use different native coordinates")
        for i in range(0, len(old["rows"]), 64):
            add(np.array(old["rows"][i:i + 64]), old["recipes"][i:i + 64])
        if len(rows) != len(old["rows"]):
            raise ArithmeticError("The input bank lost rank")
    if args.kind == "traces":
        for group in trace_groups(args.count, args.connected_only, rng, sum(heights)):
            plan = TraceGroup(group, heights)
            add(np.concatenate([plan.evaluate(x, sparse) for x in fields], axis=1),
                [{"traces": r} for r in group])
            if len(rows) == dimension:
                break
    else:
        width = int(args.kind)
        if args.exchange and width != 4:
            raise ValueError("The internal pair exchange has four external arms")
        lower, upper, exchange = corners(width, P)
        joins = [(0, 1, 2)] if width == 3 else [(0, 1, 2, 3), (0, 2, 1, 3), (0, 2, 3, 1)]
        for k in range(args.count):
            columns = list(range(len(heights)))
            rng.shuffle(columns)
            cut = rng.randrange(len(columns) + 1)
            left = column_pattern(columns[:cut], heights, width, rng)
            right = column_pattern(columns[cut:], heights, width, rng)
            crossed = rng.choice(list(combinations(range(4), 2))) if args.exchange else None
            names = [{"width": width, "left": left, "right": right, "join": j, "arm": a,
                      **({"exchange": crossed} if crossed else {})}
                     for j in joins for a in range(width)]
            block = []
            for x in fields:
                l = tensor_columns(lower, left, x.transpose(0, 2, 1))
                r = tensor_columns(upper, right, x)
                if crossed:
                    r = attach_exchange(r, crossed, exchange)
                block.append(graph_rows(l, r, width, sparse))
            add(np.concatenate(block, axis=1), names)
            if (k + 1) % 20 == 0:
                print(args.shape, width, k + 1, len(rows), flush=True)
            if len(rows) == dimension:
                break
    save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", choices=SHAPES, required=True)
    parser.add_argument("--kind", choices=("traces", "3", "4"), required=True)
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--seed", type=int, default=20261207904)
    parser.add_argument("--connected-only", action="store_true")
    parser.add_argument("--exchange", action="store_true")
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--initial", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    build(parser.parse_args())
