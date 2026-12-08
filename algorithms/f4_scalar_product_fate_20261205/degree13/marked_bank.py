"""Evaluate the degree-thirteen one-marked trace products at all 312 colour openings."""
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

from trace_bank import HEIGHTS, P, Words, flags, raw_code, trace_product
from characters import partitions
from trace_boundaries import POINT_SEED, assignment, generators

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "f4_complete_source_20261205"))
from incremental_rank import IncrementalRank

PAIRS = tuple(combinations(range(4), 2))


def recipes(lengths, marked_length, rng, count):
    spectators = list(lengths)
    spectators.remove(marked_length)
    for _ in range(count):
        slots = list(range(13))
        rng.shuffle(slots)
        tail = slots[2:marked_length + 1]
        offset = marked_length + 1
        words = []
        for length in spectators:
            words.append(slots[offset:offset+length])
            offset += length
        yield [slots[:2], tail, words]


def expand(recipe, labels, signs):
    (u, v), tail, spectators = recipe
    i, j = labels[u], labels[v]
    phase = signs * np.sign(j.astype(np.int32) - i.astype(np.int32))
    pair = 4*np.minimum(i, j) + np.maximum(i, j)
    direct = raw_code(tail, labels)
    reversed_word = raw_code(tail[::-1], labels)
    if (len(tail) + 1) % 2:
        phase *= np.sign(reversed_word.astype(np.int32) - direct.astype(np.int32))
    key = (pair << (2*len(tail))) | np.minimum(direct, reversed_word)
    return trace_product(spectators, labels, phase, key)


class MarkedTraces:
    def __init__(self, candidates):
        labels, signs = flags(HEIGHTS)
        rows = [expand(recipe, labels, signs) for recipe in candidates]
        keys = np.unique(np.concatenate([k for k, _ in rows]))
        row_ids = np.concatenate([np.full(len(k), i, dtype=np.int32)
                                  for i, (k, _) in enumerate(rows)])
        ids = np.concatenate([np.searchsorted(keys, k) for k, _ in rows])
        coeff = np.concatenate([v for _, v in rows]).astype(np.int64)
        matrix = csr_matrix((coeff, (row_ids, ids)), shape=(len(rows), len(keys)))
        self.count = len(rows)
        tail_length = len(candidates[0][1])
        spectator_lengths = sorted(map(len, candidates[0][2]))

        def unpack(length):
            nonlocal keys
            flag = 1 << (2*length)
            code = flag + (keys & (flag-1))
            keys = keys >> (2*length)
            return code

        closed = [unpack(n) for n in reversed(spectator_lengths)]
        self.closed = Words(np.concatenate(closed)) if closed else None
        self.spectators = [np.searchsorted(self.closed.words, word) for word in closed]
        tail = unpack(tail_length)
        self.opened = Words(tail)
        self.tail_ids = np.searchsorted(self.opened.words, tail)
        self.blocks = []
        for i, j in PAIRS:
            columns = np.flatnonzero(keys == 4*i+j)
            self.blocks.append((columns, matrix[:, columns].tocsr()))
        if sum(len(columns) for columns, _ in self.blocks) != len(keys):
            raise ValueError("An invalid marked pair survived the signed sum")

    def evaluate(self, first, native):
        opened = self.opened.open_colours(first, native)
        factors = np.ones(len(self.tail_ids), dtype=np.int64)
        if self.closed is not None:
            traces = self.closed.evaluate(first)
            for ids in self.spectators:
                factors = factors * traces[ids] % P
        out = np.empty((self.count, 6, 52), dtype=np.int64)
        for pair, (columns, coeff) in enumerate(self.blocks):
            values = opened[self.tail_ids[columns]] * factors[columns, None] % P
            out[:, pair] = (coeff @ values) % P
        return out.reshape(self.count, 312)


def run(per_case, points, seed, library, output, initial=None, connected=False):
    native = generators()
    sparse = csr_matrix(native.reshape(52, 676))
    if np.abs(native).sum(axis=(1,2)).max()*(P-1) >= 2**53:
        raise ArithmeticError("Marked trace contraction exceeds its exact integer range")
    seeds = list(range(POINT_SEED, POINT_SEED+points))
    assignments = [(assignment(s, native) % P).astype(np.float64) for s in seeds]
    rank = IncrementalRank(312*points, library)
    rng = random.Random(seed)
    selected, values = [], []
    if initial:
        data = json.loads(gzip.decompress(initial.read_bytes()))
        if data["shape"] != [4,3,3,3] or data["prime"] != P or seeds != data["point_seeds"]:
            raise ValueError("The initial packet uses a different source frame")
        old = np.array(data["rows"], dtype=np.uint16)
        for start in range(0, len(old), 96):
            block = old[start:start+96]
            if rank.add(block, range(start, start+len(block))) != len(block):
                raise ArithmeticError("The initial source rows lost rank")
        selected.extend(data["recipes"])
        values.extend(old)
        del data
    for lengths in ([(12,)] if connected else partitions(12, 2)):
        for marked in sorted(set(lengths)):
            group = list(recipes(lengths, marked, rng, per_case))
            for offset in range(0, len(group), 128):
                batch = group[offset:offset+128]
                engine = MarkedTraces(batch)
                fresh = np.concatenate([engine.evaluate(x, sparse) for x in assignments], axis=1)
                start = len(rank.selected)
                rank.add(fresh, range(len(batch)))
                keep = rank.selected[start:]
                selected.extend(batch[i] for i in keep)
                values.extend(fresh[i].astype(np.uint16) for i in keep)
        print(f"{tuple(lengths)}: {len(selected)} independent sources", flush=True)
    rows = np.array(values)
    cols = rank.pivots
    determinant = int(nmod_mat(rows[:, cols].tolist(), P).det())
    if not determinant or len(selected) > 999:
        raise ArithmeticError("Invalid native source certificate")
    data = {"shape":[4,3,3,3], "prime":P, "point_seeds":seeds, "recipe_seed":seed,
            "per_case":per_case, "rank":len(rows), "determinant":determinant,
            "selected_columns":cols, "recipes":selected,
            "rows":rows.tolist()}
    output.write_bytes(gzip.compress(json.dumps(data,separators=(",",":")).encode(),mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-case", type=int, default=160)
    parser.add_argument("--points", type=int, default=9)
    parser.add_argument("--seed", type=int, default=20261205999)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--initial", type=Path)
    parser.add_argument("--connected", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.per_case, args.points, args.seed, args.library, args.out, args.initial, args.connected)
