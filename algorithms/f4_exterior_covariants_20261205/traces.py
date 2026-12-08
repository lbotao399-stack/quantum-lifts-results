"""Evaluate both native marks in a trace covariant with two prescribed colour slots."""
import argparse
import gzip
import json
from pathlib import Path
import random
import sys

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_third_jet_injection_20261205"))
from covariants import IncrementalRank, P, Words, flags, generators, partitions, raw_code, trace_product

SECTORS = {("4321", 1): 2456, ("3331", 1): 656, ("3322", 1): 714, ("433", 1): 604,
           ("4321", -1): 2417, ("4222", -1): 858, ("442", -1): 749, ("3331", -1): 649}
FIRST_SEED = 202612079103


def assignments(seeds, native):
    result = []
    for seed in seeds:
        rng = random.Random(seed)
        coords = np.array([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(5)])
        matrices = (coords @ native.reshape(52, 676)).reshape(5, 26, 26)
        result.append((matrices[:4] % P, matrices[4] % P, coords[4]))
    return result


def groups(count, rng, connected):
    for spectator_degree in range(11):
        if connected and spectator_degree:
            continue
        for lengths in partitions(spectator_degree, 2) if spectator_degree else [()]:
            for a in range(11 - spectator_degree):
                b = 10 - spectator_degree - a
                if a < b:
                    continue
                for same in ((True,) if b == 0 or connected else (True, False)):
                    for start in range(0, count, 48):
                        recipes = []
                        for _ in range(start, min(start + 48, count)):
                            slots = list(range(10))
                            rng.shuffle(slots)
                            closed, pos = [], a + b
                            for size in lengths:
                                closed.append(slots[pos:pos+size])
                                pos += size
                            recipes.append({"same_trace": same, "arms": [slots[:a], slots[a:a+b]],
                                            "spectators": closed})
                        yield recipes


class WordMatrices:
    def __init__(self, codes):
        self.codes = np.unique(codes)
        self.nonempty = np.flatnonzero(self.codes != 1)
        self.words = Words(self.codes[self.nonempty]) if len(self.nonempty) else None

    def evaluate(self, fields):
        result = np.empty((len(self.codes), 26, 26), dtype=np.uint16)
        if self.codes[0] == 1:
            result[0] = np.eye(26, dtype=np.uint16)
        if self.words is None:
            return result
        halves = self.words.half_matrices(fields)
        if hasattr(self.words, "single"):
            i = self.words.single
            result[self.nonempty[i]] = fields[self.words.words[i] & 3]
        for ids, n, m, left, right in self.words.split:
            for start in range(0, len(ids), 160):
                batch = slice(start, start+160)
                val = halves[n][left[batch]] @ halves[m][right[batch]]
                result[self.nonempty[ids[batch]]] = np.remainder(val, P)
        return result


class TraceGroup:
    def __init__(self, recipes, heights, exchange, label_data=None):
        self.exchange = exchange
        labels, phase = flags(heights) if label_data is None else label_data
        data = []
        for recipe in recipes:
            left, right = recipe["arms"]
            key = (raw_code(left, labels) << (2*len(right))) | raw_code(right, labels)
            data.append(trace_product(recipe["spectators"], labels, phase.copy(), key))
        keys = np.unique(np.concatenate([k for k, c in data]))
        row = np.concatenate([np.full(len(k), j, dtype=np.int32) for j, (k, c) in enumerate(data)])
        col = np.concatenate([np.searchsorted(keys, k) for k, c in data])
        vals = np.concatenate([c for k, c in data]).astype(np.int64)
        self.action = csr_matrix((vals, (row, col)), shape=(len(data), len(keys)))
        self.empty = not len(keys)
        if self.empty:
            return
        self.same = recipes[0]["same_trace"]
        def unpack(length):
            nonlocal keys
            flag = 4**length
            codes = flag + (keys & (flag-1))
            keys = keys >> (2*length)
            return codes
        spectators = [unpack(d) for d in reversed(sorted(map(len, recipes[0]["spectators"])))]
        self.closed = Words(np.concatenate(spectators)) if spectators else None
        self.scalar_ids = [np.searchsorted(self.closed.words, c) for c in spectators]
        a, b = map(len, recipes[0]["arms"])
        right, left = unpack(b), unpack(a)
        if np.any(keys):
            raise ArithmeticError("Incorrect two-marked word decoding")
        self.words = WordMatrices(np.concatenate((left, right)))
        ids = np.column_stack([np.searchsorted(self.words.codes, c) for c in (left, right)])
        self.pairs, self.join_ids = np.unique(ids, axis=0, return_inverse=True)

    def evaluate(self, x, t, t_coords, native):
        if self.empty:
            return np.zeros((self.action.shape[0], 52), dtype=np.int64)
        fields = x.astype(np.float64)
        words = self.words.evaluate(fields)
        first, second = self.pairs.T
        if self.same:
            out = np.empty((len(first), 52), dtype=np.int64)
            for start in range(0, len(first), 128):
                s = slice(start, start + 128)
                a, b = words[first[s]].astype(float), words[second[s]].astype(float)
                forward = ((a @ t) % P) @ b
                opposite = ((b @ t) % P) @ a
                val = (forward + self.exchange * opposite) % P
                out[s] = (native @ val.transpose(0, 2, 1).reshape(-1, 676).T).T.astype(np.int64) % P
        else:
            duals = words.transpose(0, 2, 1).reshape(-1, 676)
            opened = (native @ duals.T).T.astype(np.int64) % P
            fixed = opened @ t_coords % P
            out = (opened[first] * fixed[second, None]
                   + self.exchange * opened[second] * fixed[first, None]) % P
        factor = np.ones(len(self.join_ids), dtype=np.int64)
        if self.closed is not None:
            closed = self.closed.evaluate(fields)
            for ids in self.scalar_ids:
                factor = factor * closed[ids] % P
        return self.action @ (factor[:, None] * out[self.join_ids] % P) % P


def run(args):
    dimension = SECTORS[args.shape, args.exchange]
    shape = tuple(map(int, args.shape))
    heights = tuple(sum(v > i for v in shape) for i in range(shape[0]))
    # One alternating coefficient along the fixed native direction always vanishes.
    point_count = (dimension + 50) // 51 + 7
    seeds = list(range(FIRST_SEED, FIRST_SEED + point_count))
    native = generators()
    points = assignments(seeds, native)
    sparse = csr_matrix(native.reshape(52, 676))
    rank = IncrementalRank(52 * point_count, args.library)
    recipes, rows = [], []
    if args.initial:
        old = json.loads(gzip.decompress(args.initial.read_bytes()))
        if (old["shape"], old["exchange"], old["seeds"]) != (args.shape, args.exchange, seeds):
            raise ValueError("Initial two-marked frame does not match the test")
        recipes.extend(old["recipes"])
        rows.extend(np.array(old["rows"], dtype=np.uint16))
        for j in range(0, len(rows), 64):
            block = rows[j:j+64]
            if rank.add(block, range(len(block))) != len(block):
                raise ArithmeticError("The prior native two-marked frame is dependent")
    for j, candidates in enumerate(groups(args.count, random.Random(args.seed), args.connected_only)):
        group = TraceGroup(candidates, heights, args.exchange)
        block = np.concatenate([group.evaluate(*sample, sparse) for sample in points], axis=1)
        if args.exchange == -1:
            for k, (_, _, coeffs) in enumerate(points):
                if np.any((block[:, 52*k:52*(k+1)] @ coeffs) % P):
                    raise ArithmeticError("The literal marked colour coefficient fails the exterior identity")
        before = len(rank.pivots)
        rank.add(block, range(len(candidates)))
        for idx in rank.selected[before:]:
            rows.append(block[idx].astype(np.uint16))
            recipes.append(candidates[idx])
        if (j+1) % 60 == 0:
            print(j+1, len(rows), flush=True)
        if len(rows) >= dimension:
            break
    det = int(nmod_mat(np.stack(rows)[:, rank.pivots].tolist(), P).det())
    if not det or len(rows) > dimension:
        raise ArithmeticError("The covariant minor violates its character or rank bound")
    packet = {"shape": args.shape, "exchange": args.exchange, "heights": heights, "dimension": dimension,
              "seeds": seeds, "prime": P, "recipes": recipes, "pivots": rank.pivots,
              "determinant": det, "rows": np.stack(rows).tolist()}
    args.out.write_bytes(gzip.compress(json.dumps(packet, separators=(",", ":")).encode(), mtime=0))
    print(args.shape, args.exchange, len(rows), det, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shape", required=True)
    ap.add_argument("--exchange", choices=(-1, 1), required=True, type=int)
    ap.add_argument("--count", type=int, default=40)
    ap.add_argument("--seed", type=int, default=202612079104)
    ap.add_argument("--connected-only", action="store_true")
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--initial", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    if (args.shape, args.exchange) not in SECTORS:
        ap.error("Unknown two-second-jet character sector")
    run(args)
