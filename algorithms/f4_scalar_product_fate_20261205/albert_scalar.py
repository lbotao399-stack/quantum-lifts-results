"""Evaluate the two actual degree-eleven highest scalar factors at native points."""
import argparse
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
import gzip
import json
from pathlib import Path

from flint import fmpq_mat, nmod_mat
import numpy as np

from cubic_boundaries import CUBIC, CUBIC_HASH, alt_column, reduce
from trace_boundaries import HERE, NATIVE, assignment, generators, independent


def historical_corners():
    # The original public coefficients use 3 h^{-1} and two stated integer divisors.
    raw = json.loads(gzip.decompress(NATIVE.read_bytes()))
    h = np.zeros((26, 26), dtype=np.int64)
    for i, j, value in raw["form"]:
        h[i, j] = int(value)
    inverse = 3*fmpq_mat(h.tolist()).inv()
    if any(v.denominator != 1 for v in inverse.entries()):
        raise ArithmeticError("The native scaled inverse is not integral")
    d = np.array([list(map(int, row)) for row in inverse.tolist()], dtype=np.int64)
    if not np.array_equal(h @ d, 3*np.eye(26, dtype=np.int64)):
        raise ArithmeticError("Wrong metric inverse")
    if sha256(CUBIC.read_bytes()).hexdigest() != CUBIC_HASH:
        raise ValueError("Native cubic changed")
    cubic = np.zeros((26,)*3, dtype=np.int64)
    for i, j, k, value in json.loads(CUBIC.read_bytes())["cubic"]:
        cubic[i, j, k] = int(value)
    def corner(t):
        flat = t.reshape(26, -1)
        return (flat.T @ d @ flat).reshape((26,)*4)
    lower = corner(cubic)
    raised = corner((d @ cubic) @ d)
    if np.any(raised % 9) or np.gcd.reduce(raised.ravel()) != 9 or np.gcd.reduce(lower.ravel()) != 1:
        raise ArithmeticError("The archived corner divisors changed")
    return lower, (raised//9).transpose(0, 2, 1, 3)


def factors(first, base, prime, shapes):
    low, high = base
    def alt(value, inputs, omitted):
        letters = [inputs[i] for i in range(4) if i != omitted]
        return (-1)**omitted * alt_column(value, letters, (0, 1, 2), prime)
    left = np.array([alt(low, first.transpose(0, 2, 1), i).ravel() for i in range(4)])
    right = [alt(high, first, k) for k in range(4)]
    triples = {(i, 3, 3) for i in range(4)}
    if "3332" in shapes:
        triples |= {(i, j, 3) for i, j in combinations_with_replacement(range(4), 2)}
    scores = {}
    for j, k in sorted({(j, k) for t in triples for _, j, k in permutations(t)}):
        mid = alt(right[k], first, j)
        values = reduce(left @ mid.ravel(), prime)
        scores.update({(i, j, k): int(v) for i, v in enumerate(values)})
    symmetric = {t: sum(scores[w] for w in permutations(t)) % prime for t in triples}
    gram = (first.reshape(4, -1) @ first.transpose(0, 2, 1).reshape(4, -1).T).astype(np.int64)
    result = {"4331": sum(symmetric[i, 3, 3]*int(gram[i, 0]) for i in range(4)) % prime}
    if "3332" in shapes:
        result["3332"] = sum(symmetric[min(i,j), max(i,j), 3]*int(gram[i,j])
                             for i in range(4) for j in range(4)) % prime
    return result


def run():
    p = 1009
    shapes = ("4331", "3332")
    base = [(v % p).astype(np.float64) for v in historical_corners()]
    matrices = generators()
    traces = {s: json.loads((HERE/f"trace-{s}.json").read_bytes()) for s in shapes}
    frames = {s: traces[s]["point_seeds"] for s in shapes}
    rows = {s: [] for s in shapes}
    for seed in sorted(set(sum(frames.values(), []))):
        needed = [s for s in shapes if seed in frames[s]]
        values = factors((assignment(seed, matrices) % p).astype(np.float64), base, p, needed)
        for s in needed:
            rows[s].append(values[s])
    result = {}
    for s in shapes:
        bank = traces[s]["rows"][:]
        for width in (3, 4):
            bank.extend(json.loads((HERE/f"cubic{width}-{s}.json").read_bytes())["added_rows"])
        table = np.array(bank + [rows[s]])
        selected = independent(table, p)
        cols = independent(table[selected].T, p)
        result[s] = {"point_seeds": frames[s], "prime": p, "row": rows[s],
                     "known_boundaries": len(bank), "augmented_rank": len(selected),
                     "selected_points": cols,
                     "minor_determinant": int(nmod_mat(table[selected][:, cols].tolist(), p).det())}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = run()
    args.out.write_text(json.dumps(data, separators=(",", ":"))+"\n")
    print({s: (r["known_boundaries"], r["augmented_rank"], r["minor_determinant"])
           for s, r in data.items()}, flush=True)
