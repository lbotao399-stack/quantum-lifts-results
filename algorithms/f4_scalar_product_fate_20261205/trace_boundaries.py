"""Native odd-trace boundaries in a degree-eleven highest-weight space."""
import argparse
from collections import Counter
from functools import cache
import gzip
import hashlib
from itertools import permutations, product
import json
from math import prod
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np

from characters import HERE, partitions, transpose

NATIVE = HERE.parent / "f4_resume_20261204/native26.json.gz"
NATIVE_HASH = "49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0"
POINT_SEED = 20261205000
RECIPE_SEED = 2026120567


def generators():
    raw = NATIVE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != NATIVE_HASH:
        raise ValueError("Native representation changed")
    native = json.loads(gzip.decompress(raw))
    matrices = np.zeros((52, 26, 26), dtype=np.int64)
    metric = np.zeros((26, 26), dtype=np.int64)
    for n, entries in enumerate(native["matrices"]):
        for i, j, v in entries:
            matrices[n, i, j] = int(v)
    for i, j, v in native["form"]:
        metric[i, j] = int(v)
    if np.any(matrices.transpose(0, 2, 1) @ metric + metric @ matrices):
        raise ArithmeticError("Native matrices do not preserve the metric")
    return matrices


def assignment(seed, matrices):
    rng = random.Random(seed)
    coeff = np.array([[rng.randrange(-3, 4) for _ in matrices] for _ in range(4)])
    return (coeff @ matrices.reshape(len(matrices), -1)).reshape(4, 26, 26)


def parity(order):
    return (-1)**sum(i > j for k, i in enumerate(order) for j in order[k+1:])


@cache
def assignments(heights):
    return [(sum(perms, ()), prod(parity(p) for p in perms))
            for perms in product(*(permutations(range(n)) for n in heights))]


@cache
def necklace(word):
    positive = min(word[k:] + word[:k] for k in range(len(word)))
    rev = word[::-1]
    negative = min(rev[k:] + rev[:k] for k in range(len(word)))
    sign = (-1)**len(word)
    if positive == negative and sign < 0:
        return (), 0
    return (negative, sign) if negative < positive else (positive, 1)


def trace_expansion(recipe, heights):
    terms = Counter()
    for labels, sign in assignments(heights):
        factors = []
        for slots in recipe:
            w, factor = necklace(tuple(labels[s] for s in slots))
            if not factor:
                break
            factors.append(w)
            sign *= factor
        else:
            terms[tuple(sorted(factors))] += sign
    return {key: v for key, v in terms.items() if v}


def recipes(per_case):
    rng = random.Random(RECIPE_SEED)
    for lengths in partitions(11, 2):
        for _ in range(per_case):
            slots = list(range(11))
            rng.shuffle(slots)
            at = 0
            recipe = []
            for n in lengths:
                recipe.append(tuple(slots[at:at+n]))
                at += n
            yield tuple(recipe)


def trace_values(words, first, prime):
    # Every half-word product and Frobenius contraction is reduced before reuse.
    # At either prime, 26^2 (p-1)^2 < 2^31.
    @cache
    def half(w):
        if len(w) == 1:
            return first[w[0]]
        return (half(w[:-1]) @ first[w[-1]]) % prime

    values = []
    for w in words:
        k = len(w)//2
        values.append(np.sum(half(w[:k]) * half(w[k:]).T) % prime)
    half.cache_clear()
    return values


def evaluate(expansions, points, prime):
    from scipy.sparse import csr_matrix
    monomials = sorted({m for poly in expansions for m in poly})
    words = sorted({word for m in monomials for word in m})
    words_at = {w: i for i, w in enumerate(words)}
    matrices = generators()
    values = np.array([trace_values(words, assignment(seed, matrices) % prime, prime)
                       for seed in points], dtype=np.int64).T
    entries = np.ones((len(monomials), len(points)), dtype=np.int64)
    for j, m in enumerate(monomials):
        for w in m:
            entries[j] = entries[j] * values[words_at[w]] % prime
    monomial_at = {m: i for i, m in enumerate(monomials)}
    rows, cols, coeff = [], [], []
    for i, poly in enumerate(expansions):
        for m, v in poly.items():
            rows.append(i)
            cols.append(monomial_at[m])
            coeff.append(v)
    linear = csr_matrix((coeff, (rows, cols)), shape=(len(expansions), len(monomials)),
                        dtype=np.int64)
    return linear @ entries % prime


def independent(rows, prime):
    if not len(rows):
        return []
    matrix = nmod_mat(rows.T.tolist(), prime).rref()[0]
    return [next(j for j, a in enumerate(row) if a) for row in matrix.tolist() if any(row)]


def run(shape, per_case, npoints, prime):
    heights = transpose(shape)
    candidates = list(recipes(per_case))
    expansions = [trace_expansion(recipe, heights) for recipe in candidates]
    points = list(range(POINT_SEED, POINT_SEED + npoints))
    rows = evaluate(expansions, points, prime)
    selected = independent(rows, prime)
    minor_rows = rows[selected]
    columns = independent(minor_rows.T, prime)
    matrix = minor_rows[:, columns]
    return {"ordinary_shape": shape, "column_heights": heights, "prime": prime,
            "per_trace_partition": per_case, "candidate_count": len(candidates),
            "point_seeds": points, "source": "half of the adjacent-swap reversal of the first odd trace",
            "selected_recipe_ids": selected, "recipes": [candidates[j] for j in selected],
            "selected_points": columns, "rank_lower_bound": len(selected),
            "minor_determinant": int(nmod_mat(matrix.tolist(), prime).det()),
            "rows": minor_rows.tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", choices=("4331", "3332"), default="4331")
    parser.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    parser.add_argument("--per-case", type=int, default=32)
    parser.add_argument("--points", type=int, default=72)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(tuple(map(int, args.shape)), args.per_case, args.points, args.prime)
    args.out.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print({k: result[k] for k in ("ordinary_shape", "candidate_count", "rank_lower_bound",
                                  "minor_determinant")}, flush=True)
