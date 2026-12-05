"""Verify the stored right inverse by direct coefficient reduction and native colour traces."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.sparse import csr_matrix

from certificate import HERE, PRIMARY
from verify import ALGORITHMS, unpack


def nonzero(polynomial):
    return {t: c for t, c in polynomial.items() if c}


def check_all_colours():
    raw = (ALGORITHMS / "f4_resume_20261204/native26.json.gz").read_bytes()
    generators = np.zeros((52, 26, 26), dtype=np.int64)
    for m, entries in enumerate(json.loads(gzip.decompress(raw))["matrices"]):
        for i, j, v in entries:
            generators[m, i, j] = int(v)
    pairs = generators[:, None] @ generators[None, :]
    gram = np.trace(pairs, axis1=2, axis2=3)
    ordinary = csr_matrix(pairs.reshape(52**2, 26**2))
    reversed_indices = csr_matrix(pairs.swapaxes(2, 3).reshape(52**2, 26**2))
    four = (ordinary @ reversed_indices.T).toarray().reshape((52,)*4)
    if not np.array_equal(four, four.transpose(3, 2, 1, 0)):
        raise ValueError("Native quartic reflection identity failed")
    for i in range(52):
        trace_sum = four[i] + four[i].transpose(0, 2, 1) + four[i].transpose(1, 0, 2)
        pairing = (gram[i, :, None, None] * gram[None, :, :]
                   + gram[i, None, :, None] * gram[:, None, :]
                   + gram[i, None, None, :] * gram[:, :, None])
        if not np.array_equal(12 * trace_sum, pairing):
            raise ValueError("Native polarized quartic mismatch")
    return four.size


def canonical_epsilon(words):
    offsets = (0, 4, 8, 11)
    order = [[] for _ in offsets]
    pattern = []
    for word in words:
        groups = []
        for s in word:
            group = max(i for i, first in enumerate(offsets) if first <= s)
            order[group].append(s)
            groups.append(group)
        pattern.append(tuple(groups))
    swaps = sum(a > b for seq in order for i, a in enumerate(seq) for b in seq[i+1:])
    return tuple(pattern), (-1)**swaps


def differentiate(record, target):
    residual = Counter({target: Fraction(1)})
    for num, den, raw in record["terms"]:
        single = [[tuple(t) for t in word] for word in raw]
        sites = [(t, i) for t, word in enumerate(single) for i, tok in enumerate(word) if len(tok) == 2]
        if len(sites) != 1:
            raise ValueError("Wrong source degree")
        t, i = sites[0]
        left, right = single[t][i]
        for coefficient, pair in ((-1, (left, right)), (1, (right, left))):
            scalar = []
            for s, word in enumerate(single):
                if s == t:
                    scalar.append(tuple(x[0] for x in word[:i]) + pair + tuple(x[0] for x in word[i+1:]))
                else:
                    scalar.append(tuple(x[0] for x in word))
            residual[tuple(scalar)] += coefficient * Fraction(num, den)
    return nonzero(residual)


def canonical_trace(word):
    return min(t[j:] + t[:j] for t in (word, word[::-1]) for j in range(len(word)))


@lru_cache(None)
def reduce_quartic(word):
    w = canonical_trace(word)
    if len(w) == 2:
        return {(w,): Fraction(1)}
    if len(w) != 4 or len(set(w)) != 4:
        raise ValueError("Invalid labelled quartic")
    orbits = sorted({canonical_trace(tuple(p)) for p in permutations(w)})
    if w != orbits[-1]:
        return {(w,): Fraction(1)}
    answer = {(x,): Fraction(-1) for x in orbits[:-1]}
    for r in (1, 2, 3):
        pairs = ((w[0], w[r]), tuple(w[j] for j in (1, 2, 3) if j != r))
        key = tuple(sorted(canonical_trace(pair) for pair in pairs))
        answer[key] = Fraction(1, 12)
    return answer


def sign(perm):
    cycles = 0
    seen = set()
    for i in range(len(perm)):
        if i in seen:
            continue
        cycles += 1
        while i not in seen:
            seen.add(i)
            i = perm[i]
    return (-1)**(len(perm)-cycles)


def gram_check(residual, ratio):
    pairs_only = Counter()
    for words, term in residual.items():
        for factors in product(*(reduce_quartic(w).items() for w in words)):
            monomial = tuple(sorted(w for factor, _ in factors for w in factor))
            pairs_only[monomial] += term * prod(c for _, c in factors)
    pairs_only = nonzero(pairs_only)
    if any(len(w) != 2 for term in pairs_only for w in term):
        raise ValueError("A noncommuting trace remains")
    p3, p4 = tuple(permutations(range(3))), tuple(permutations(range(4)))
    det = Counter()
    for a, b in product(p3, p4):
        key = tuple(sorted(tuple(sorted((i, j))) for seq in (a, b) for i, j in enumerate(seq)))
        det[key] += sign(a) * sign(b)
    # Accumulate integers for each coefficient separately, then apply the rational weight.
    actual = Counter()
    labels = [(a+b+c+d, sign(a)*sign(b)*sign(c)*sign(d)) for a, b, c, d in product(p4, p4, p3, p3)]
    for pairs, coeff in pairs_only.items():
        integer = Counter()
        for z, orientation in labels:
            key = tuple(sorted(tuple(sorted((z[i], z[j]))) for i, j in pairs))
            integer[key] += orientation
        for key, value in integer.items():
            actual[key] += value * coeff
    if nonzero(actual) != {k: ratio*v for k, v in nonzero(det).items()}:
        raise ValueError("Gram remainder differs in the complete polynomial ring")


def verify_graphs(graphs):
    sys.path.insert(0, str(ALGORITHMS / "f4_native_checkpoint_20261204/albert_bank"))
    from generate_candidates import half_words
    bank = json.loads((ALGORITHMS / "f4_native_checkpoint_20261204/albert_bank/candidates.json").read_bytes())
    checked = set()
    for _, n in graphs:
        for side in ("left", "right"):
            k = bank["candidates"][n][side + "_half"]
            if (side, k) in checked:
                continue
            checked.add((side, k))
            pattern = bank["half_patterns"][k]
            free, image = Counter(), Counter()
            for c, words in half_words(pattern, side):
                free[words] += c
            for c, words in half_words(pattern, side, marked=True):
                marks = [(t, i, tok) for t, w in enumerate(words) for i, tok in enumerate(w) if len(tok) == 2]
                if len(marks) != 1:
                    raise ValueError("Cubic half needs one mark")
                t, j, (a, b) = marks[0]
                for orientation, split in ((1, ((a,), (b,))), (-1, ((b,), (a,)))):
                    word = words[t][:j] + split + words[t][j+1:]
                    image[words[:t]+(word,)+words[t+1:]] += orientation*c
            if nonzero(free) != nonzero(image):
                raise ValueError("Cubic half fails the free-word Q0 identity")
    return len(checked)


def verify(work):
    packet = json.loads(gzip.decompress((HERE / "data/trace-primitives.json.gz").read_bytes()))
    primary = work / "primary" / PRIMARY
    bank = json.loads((primary.parents[2] / "candidates.json").read_bytes())["candidates"]
    ids = json.loads(primary.read_bytes())["certificate"]["candidate_ids"]
    cartan = json.loads((HERE / "data/cartan.json").read_bytes())["row"]
    colours = check_all_colours()
    records = packet["trace_primitives"]
    if [r["basis_position"] for r in records] != list(range(1, 543)):
        raise ValueError("Incomplete list of trace primitives")
    for r in records:
        k = r["basis_position"]
        if ids[k] != r["recipe_id"]:
            raise ValueError("Target recipe mismatch")
        target = tuple(tuple(x[0] for x in w) for w in bank[ids[k]]["traces"])
        residual = differentiate(r, target)
        if cartan[k] == 0:
            by_pattern = Counter()
            for words, value in residual.items():
                pattern, orientation = canonical_epsilon(words)
                by_pattern[pattern] += orientation * value
            if nonzero(by_pattern):
                raise ValueError("Trace image differs in the alternating free words")
        else:
            gram_check(residual, Fraction(cartan[k], cartan[0]))
    selected = json.loads((HERE / "data/minor.json").read_bytes())["added"]
    graphs = [["four", k] for k in range(48)] + selected
    if graphs != packet["graph_left_openings"] or any(cartan[len(ids):]):
        raise ValueError("Graph list differs from the native terminal basis")
    return {"ordered_native_quartics": colours, "trace_images": len(records),
            "graph_images": len(graphs), "distinct_opened_half_patterns": verify_graphs(graphs),
            "image_rank": len(graphs) + len(records), "middle_kernel_dimension": 3720-len(graphs)-len(records)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = args.archive_root or Path(tmp)
        if not args.archive_root:
            unpack(root)
        print(json.dumps(verify(root), sort_keys=True))
