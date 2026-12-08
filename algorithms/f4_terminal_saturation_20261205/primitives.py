"""Construct native length-thirteen trace primitives before the original epsilon sums."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import gzip
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from cartan import HEIGHTS, parity
from certificate import HERE, PRIMARY, pinned_receipt
from verify import ALGORITHMS, unpack

COLUMNS = tuple(g for g, height in enumerate(HEIGHTS) for _ in range(height))


def clean(poly):
    return {k: v for k, v in poly.items() if v}


def path_to_word(traces, t, desired):
    """Each emitted mark differentiates to the current word minus its adjacent swap."""
    current = list(traces[t])
    for place, target in enumerate(desired):
        at = current.index(target, place)
        while at > place:
            left, right = current[at-1:at+1]
            marked = tuple(current[:at-1] + [left + right] + current[at+1:])
            yield traces[:t] + (marked,) + traces[t+1:]
            current[at-1:at+1] = (right, left)
            at -= 1


def q0(primitives):
    result = Counter()
    for traces, coeff in primitives.items():
        sites = [(t, i, token) for t, word in enumerate(traces)
                 for i, token in enumerate(word) if len(token) == 2]
        if len(sites) != 1:
            raise ValueError("A primitive must contain exactly one second jet")
        t, i, (j, k) = sites[0]
        word = traces[t]
        for sign, pair in ((1, ((j,), (k,))), (-1, ((k,), (j,)))):
            changed = word[:i] + pair + word[i+1:]
            result[traces[:t] + (changed,) + traces[t+1:]] += sign * coeff
    return clean(result)


def trace_primitive(traces):
    terms = Counter()
    for t, word in enumerate(traces):
        for i, j in combinations(range(len(word)), 2):
            if COLUMNS[word[i][0]] == COLUMNS[word[j][0]]:
                desired = list(word)
                desired[i], desired[j] = desired[j], desired[i]
                for marked in path_to_word(traces, t, desired):
                    terms[marked] += Fraction(1, 2)
                swapped = traces[:t] + (tuple(desired),) + traces[t+1:]
                if q0(terms) != {traces: Fraction(1, 2), swapped: Fraction(-1, 2)}:
                    raise ArithmeticError("Slot transposition failed")
                return clean(terms), {}, "transposition"

    expected = Counter()
    tail = Counter()
    def quartics(words, factor):
        for t, word in enumerate(words):
            if len(word) == 2:
                continue
            if len(word) != 4:
                raise ValueError("Unhandled trace length")
            expected[words] += factor
            for ordered in permutations(word):
                permuted = words[:t] + (ordered,) + words[t+1:]
                expected[permuted] -= factor / 24
                for marked in path_to_word(words, t, ordered):
                    terms[marked] += factor / 24
            for j in (1, 2, 3):
                pair1 = (word[0], word[j])
                pair2 = tuple(word[i] for i in (1, 2, 3) if i != j)
                quartics(words[:t] + (pair1, pair2) + words[t+1:], factor / 36)
            return
        tail[words] += factor
    quartics(traces, Fraction(1))
    if q0(terms) != clean(expected):
        raise ArithmeticError("Quartic trace word differences failed")
    return clean(terms), clean(tail), "quartic"


def check_quartic(native):
    diagonal = np.zeros((4, 26), dtype=np.int64)
    for m, entries in enumerate(native["matrices"][:4]):
        for i, j, value in entries:
            if i != j:
                raise ValueError("Nondiagonal Cartan generator")
            diagonal[m, i] = int(value)
    gram = diagonal @ diagonal.T
    residual = Counter()
    for i, j, k, l in product(range(4), repeat=4):
        exponent = tuple(sorted((i, j, k, l)))
        residual[exponent] += 12 * int((diagonal[i]*diagonal[j]*diagonal[k]*diagonal[l]).sum())
        residual[exponent] -= int(gram[i, j] * gram[k, l])
    if len(residual) != 35 or clean(residual):
        raise ArithmeticError("Full Cartan quartic identity failed")
    return len(residual)


def gram_polynomials(tails):
    choices = [list(permutations(range(h))) for h in HEIGHTS]
    permuted = list(product(*choices))
    labels = np.array([sum(p, ()) for p in permuted], dtype=np.int64)
    phases = np.array([np.prod([parity(x) for x in p]) for p in permuted], dtype=np.int64)
    codes = np.zeros((4, 4), dtype=np.int64)
    for n, (i, j) in enumerate((i, j) for i in range(4) for j in range(i, 4)):
        codes[i, j] = codes[j, i] = 8**n
    # Seven factors make each base-eight exponent unambiguous.
    gram = Counter()
    for p, q in product(permutations(range(3)), permutations(range(4))):
        key = sum(int(codes[i, j]) for perm in (p, q) for i, j in enumerate(perm))
        gram[key] += parity(p)*parity(q)
    gram = clean(gram)
    ratios = {}
    for position, tail in tails.items():
        actual = Counter()
        for words, factor in tail.items():
            code = sum(codes[labels[:, i], labels[:, j]] for ((i,), (j,)) in words)
            keys, inverse = np.unique(code, return_inverse=True)
            count = np.zeros(len(keys), dtype=np.int64)
            np.add.at(count, inverse, phases)
            for k, v in zip(keys, count):
                actual[int(k)] += factor * int(v)
        actual = clean(actual)
        key = min(gram)
        ratio = actual[key] / gram[key]
        if actual != {k: ratio*v for k, v in gram.items()}:
            raise ArithmeticError("Gram polynomial mismatch")
        ratios[position] = ratio
    return len(gram), ratios


def build(work):
    path = work / "primary" / PRIMARY
    rec = pinned_receipt(path, "156dbaa25e33689808b787caa65c88ea563a9055815da61900d0ae8257d7edc0")
    bank_raw = (path.parents[2] / "candidates.json").read_bytes()
    if hashlib.sha256(bank_raw).hexdigest() != "a6debb642f325b42351cdbc8460f5f9aeb98031c23d7f96ca1b7e6d4c7243174":
        raise ValueError("Changed initial recipes")
    bank = json.loads(bank_raw)["candidates"]
    raw = (ALGORITHMS / "f4_resume_20261204/native26.json.gz").read_bytes()
    if hashlib.sha256(raw).hexdigest() != json.loads((HERE / "registration.json").read_bytes())["native26_sha256"]:
        raise ValueError("Changed native colour matrices")
    quartic_checks = check_quartic(json.loads(gzip.decompress(raw)))
    records, tails = [], {}
    for k, n in enumerate(rec["certificate"]["candidate_ids"]):
        row = bank[n]
        if row["kind"] == "gram_determinant_product":
            if k != 0:
                raise ValueError("Gram complement moved")
            continue
        traces = tuple(tuple(tuple(slot) for slot in word) for word in row["traces"])
        terms, tail, method = trace_primitive(traces)
        if tail:
            tails[k] = tail
        records.append({"basis_position": k, "recipe_id": n, "method": method,
                        "terms": [[v.numerator, v.denominator, words] for words, v in sorted(terms.items())]})
    count, ratios = gram_polynomials(tails)
    cartan = json.loads((HERE / "data/cartan.json").read_bytes())["row"]
    for index in range(1, 543):
        if ratios.get(index, 0) != Fraction(cartan[index], cartan[0]):
            raise ArithmeticError("The formal reduction differs from the integral functional")
    selected = json.loads((HERE / "data/minor.json").read_bytes())["added"]
    cubes = [["four", i] for i in range(48)] + selected
    return {"trace_primitives": records, "graph_left_openings": cubes,
            "quartic_cartan_coefficients": quartic_checks, "gram_monomials": count,
            "gram_remainders": {str(k): str(v) for k, v in ratios.items()},
            "right_inverse_dimension": len(records) + len(cubes)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = args.archive_root or Path(tmp)
        if not args.archive_root:
            unpack(root)
        packet = build(root)
    raw = json.dumps(packet, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "data/trace-primitives.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise ArithmeticError("The published native primitives differ from reconstruction")
    print(json.dumps({"split_dimension": packet["right_inverse_dimension"], "trace_primitives": len(packet["trace_primitives"]),
                      "trace_marked_terms": sum(len(row["terms"]) for row in packet["trace_primitives"]),
                      "graph_primitives": len(packet["graph_left_openings"]), "gram_terms": packet["gram_monomials"],
                      "ratios": packet["gram_remainders"], "sha256": hashlib.sha256(raw).hexdigest()}))


if __name__ == "__main__":
    main()
