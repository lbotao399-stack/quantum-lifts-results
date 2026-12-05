"""Exact native integer action of any one-marked trace bank at the scalar frame."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from trace_bank import HEIGHTS, Words, expand, flags
from trace_boundaries import POINT_SEED, assignment, generators

LIMIT = 2**62


def maximum(array):
    return max(int(array.max(initial=0)), -int(array.min(initial=0)))


def integral_traces(words, first):
    matrices = first.astype(np.float64)
    table = {1:matrices[words.halves[1] & 3]}
    for length in range(2, max(words.halves)+1):
        current = np.empty((len(words.halves[length]), 26, 26), dtype=np.float64)
        for i, (indices, prefixes) in enumerate(words.steps[length]):
            if len(indices):
                before = table[length-1][prefixes].reshape(-1, 26)
                if maximum(before)*int(np.abs(first[i]).sum(axis=0).max()) >= 2**53:
                    raise OverflowError("Integer half-word exceeds exact binary64")
                current[indices] = (before @ matrices[i]).reshape(-1, 26, 26)
        table[length] = current
    table = {n:values.astype(np.int64) for n,values in table.items()}
    result = np.empty(len(words.words), dtype=object)
    for index, n, m, left, right in words.split:
        for start in range(0,len(index),256):
            part = slice(start, start+256)
            a = table[n][left[part]]
            b = table[m][right[part]]
            def dot(v):
                if 676*maximum(a)*maximum(v) >= LIMIT:
                    raise OverflowError("Native dot exceeds its signed-integer bound")
                return np.einsum("kij,kji->k", a, v)
            if not maximum(a) or 676*maximum(a)*maximum(b) < LIMIT:
                value = dot(b)
            else:
                # In the balanced representation the final digit also terminates for negatives.
                base = 2**16
                value = np.zeros(len(a), dtype=object)
                power = 1
                while np.any(b):
                    digit = (b + base//2) % base - base//2
                    value += power*dot(digit).astype(object)
                    b = (b-digit)//base
                    power *= base
            result[index[part]] = value
    return result


def exact_product(matrix, values):
    # Store each signed digit in int64, apply the sparse integer coefficients, then
    # recombine in Python integers. Each column alternation has 24^3 summands.
    base = 2**25
    bound = int(np.abs(matrix).sum(axis=1).max())
    if bound*(base//2) >= LIMIT:
        raise OverflowError("Sparse action inner product exceeds signed int64")
    out = np.zeros(matrix.shape[0], dtype=object)
    power = 1
    while np.any(values):
        digit = np.asarray((values+base//2) % base - base//2, dtype=np.int64)
        out += power*(matrix @ digit).astype(object)
        values = (values - digit)//base
        power *= base
    return out


def trace_plan(source):
    labels, signs = flags(HEIGHTS)
    groups = defaultdict(list)
    for i, (pair, tail, rest) in enumerate(source):
        a,b = pair
        shapes = tuple(sorted([len(tail)+2]+[len(w) for w in rest]))
        positive = [[a,b,*tail],*rest]
        negative = [[b,a,*tail],*rest]
        keys1, c1 = expand(positive, labels, signs)
        keys2, c2 = expand(negative, labels, signs)
        groups[shapes].append((i, np.concatenate((keys1,keys2)), np.concatenate((c1,-c2))))
    plans, all_words = [], []
    for lengths, rows in groups.items():
        keys = np.unique(np.concatenate([k for _,k,_ in rows]))
        cols = np.concatenate([np.searchsorted(keys, k) for _,k,_ in rows])
        ids = np.concatenate([np.full(len(k), j) for j,(_,k,_) in enumerate(rows)])
        values = np.concatenate([v for _,_,v in rows]).astype(np.int64)
        matrix = csr_matrix((values,(ids,cols)),shape=(len(rows),len(keys)))
        matrix.eliminate_zeros()
        factors = []
        for length in reversed(lengths):
            flag = 1 << (2*length)
            factors.append(flag + (keys & (flag-1)))
            keys = keys >> (2*length)
        if np.any(keys):
            raise ArithmeticError("Invalid scalar trace key")
        all_words.extend(factors)
        plans.append(([i for i,_,_ in rows], matrix, factors))
    words = Words(np.concatenate(all_words))
    return words, [(ids, matrix, [np.searchsorted(words.words,w) for w in factors])
                   for ids, matrix, factors in plans]


def evaluate(first, words, plans, count):
    trace = integral_traces(words, first)
    result = np.empty(count, dtype=object)
    for positions, matrix, factors in plans:
        values = np.ones(matrix.shape[1], dtype=object)
        for indices in factors:
            values *= trace[indices]
        result[positions] = exact_product(matrix, values)
    return result.tolist()


def run(path, point_count, checkpoint, output):
    from hashlib import sha256
    raw = path.read_bytes()
    packet = json.loads(gzip.decompress(raw))
    recipes = packet["recipes"]
    words, plans = trace_plan(recipes)
    seeds = list(range(POINT_SEED, POINT_SEED+point_count))
    key = {"packet_sha256":sha256(raw).hexdigest(),"point_seeds":seeds}
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**key,"columns":[]}
    if {k:saved[k] for k in key} != key:
        raise ValueError("Checkpoint input or frame changed")
    native = generators()
    for seed in seeds[len(saved["columns"]):]:
        saved["columns"].append(evaluate(assignment(seed, native), words, plans, len(recipes)))
        if len(saved["columns"]) % 5 == 0 or len(saved["columns"]) == len(seeds):
            tmp = checkpoint.with_suffix(".tmp")
            tmp.write_text(json.dumps(saved,separators=(",",":")))
            tmp.replace(checkpoint)
            print(f'{len(saved["columns"])}/{len(seeds)} exact columns', flush=True)
    result = {**key,"source_count":len(recipes),"rows":list(zip(*saved["columns"]))}
    output.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--points", type=int, default=180)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.points, args.checkpoint, args.out)
