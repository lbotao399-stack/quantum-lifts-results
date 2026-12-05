"""Independent integer replay of scalar frames, trace primitives and Albert factors."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
import random

import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
BANK = HERE.parent / "f4_native_checkpoint_20261204/albert_bank"
P = 1009


def sign(word):
    return (-1)**sum(x > y for n, y in enumerate(word) for x in word[:n])


def inputs():
    raw = (HERE.parent/"f4_resume_20261204/native26.json.gz").read_bytes()
    cubic_raw = (BANK/"cubic.json").read_bytes()
    if (sha256(raw).hexdigest() != "49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0"
        or sha256(cubic_raw).hexdigest() != "03ad3705cc69c129c53b4c6b2e43891e910b2c619a7f6a9bf24070b821937221"):
        raise ValueError("Unexpected native input")
    native = json.loads(gzip.decompress(raw))
    matrices = np.zeros((52, 26, 26), dtype=np.int64)
    for n, entries in enumerate(native["matrices"]):
        for i, j, v in entries:
            matrices[n, i, j] = Fraction(v)
    metric = np.zeros((26, 26), dtype=np.int64)
    for i, j, v in native["form"]:
        metric[i, j] = Fraction(v)
    inverse = np.zeros_like(metric)
    for i, j, num, den in json.loads((BANK/"input-verification.json").read_bytes())["inverse_metric"]:
        inverse[i, j] = num*pow(den, -1, P) % P
    if np.any(matrices.swapaxes(1, 2) @ metric + metric @ matrices):
        raise ArithmeticError("Trace reversal is unavailable")
    if not np.array_equal(metric @ inverse % P, np.eye(26)):
        raise ArithmeticError("Wrong native pairing")
    cubic = np.zeros((26,)*3, dtype=np.int64)
    for i, j, k, v in json.loads(cubic_raw)["cubic"]:
        cubic[i, j, k] = v
    raised = np.einsum("ui,ijk->ujk", inverse, cubic) % P
    raised = np.einsum("vj,ujk->uvk", inverse, raised) % P
    raised = np.einsum("wk,uvk->uvw", inverse, raised) % P
    def connect(x, pairing):
        return ((x.reshape(676,26) @ pairing % P) @ x.reshape(26,676) % P).reshape((26,)*4)
    return matrices, {3: (cubic % P, raised), 4: (connect(cubic, inverse), connect(raised, metric))}


def verify_odd_primitive(recipe):
    odd = next(w for w in recipe if len(w) % 2)
    initial = tuple(odd)
    desired = initial[::-1]
    current = list(initial)
    terms = Counter()
    for i, want in enumerate(desired):
        at = current.index(want, i)
        while at > i:
            u, v = current[at-1:at+1]
            prefix, suffix = tuple(current[:at-1]), tuple(current[at+1:])
            terms[prefix+(u,v)+suffix] += 1
            terms[prefix+(v,u)+suffix] -= 1
            current[at-1:at+1] = [v, u]
            at -= 1
    if {w:c for w,c in terms.items() if c} != {initial:1, desired:-1}:
        raise ArithmeticError("The bracket primitive did not telescope")


def prepare_traces(recipes, heights):
    assignments = list(product(*(permutations(range(n)) for n in heights)))
    weights = np.array([np.prod([sign(v) for v in t]) for t in assignments], dtype=np.int64)
    labels = [sum(t, ()) for t in assignments]
    indices, plans = {}, []
    for recipe in recipes:
        verify_odd_primitive(recipe)
        rows = []
        for word in recipe:
            row = []
            for point in labels:
                ordered = tuple(point[i] for i in word)
                cyclic = min(ordered[j:] + ordered[:j] for j in range(len(word)))
                row.append(indices.setdefault(cyclic, len(indices)))
            rows.append(np.array(row))
        plans.append(rows)
    return list(indices), plans, weights


def traces(first, words, plans, signs):
    @cache
    def prefix(w):
        if len(w) == 1:
            return first[w[0]]
        return first[w[0]] @ prefix(w[1:]) % P
    trace = []
    for word in words:
        n = (len(word)+1)//2
        trace.append(np.einsum("ij,ji->", prefix(word[:n]), prefix(word[n:])) % P)
    prefix.cache_clear()
    trace = np.array(trace)
    result = []
    for plan in plans:
        value = signs.copy()
        for ids in plan:
            value = value * trace[ids] % P
        result.append(int(np.sum(value)) % P)
    return result


def alternate(value, matrices, axes, labels):
    # Direct signed permutation expansion. Prefixes are shared only within one column.
    total = np.zeros_like(value)
    def visit(partial, remaining, node):
        if not remaining:
            total[:] += sign(partial)*node
            return
        axis = axes[len(partial)]
        moved = np.moveaxis(node, axis, 0)
        for i in remaining:
            target = matrices[i] @ moved.reshape(26, -1) % P
            visit(partial+(i,), tuple(k for k in remaining if k != i),
                  np.moveaxis(target.reshape(moved.shape), 0, axis))
    visit((), tuple(labels), value)
    return total % P


def graph_values(first, base, specs, shapes):
    ordinary = tuple(csr_matrix(v) for v in first)
    dual = tuple(v.T.tocsr() for v in ordinary)
    @cache
    def half(width, left, columns):
        value = base[width][0 if left else 1]
        for axes in columns:
            value = alternate(value, dual if left else ordinary, axes, range(len(axes)))
        return value
    graphs = []
    for width, spec in specs:
        left, right = spec["left"], spec["right"]
        if "mark" in spec or "cross" in spec:
            raise ValueError("Unrecognized nonbaseline pivot")
        arm, other1, other2 = left[0]
        # The two consecutive actions are the two ordered terms of the native commutator.
        lc = ((arm, arm, other1, other2),)+tuple(map(tuple, left[1:]))
        lv = half(width, True, lc)
        rv = half(width, False, tuple(map(tuple, right)))
        # Relabel the left arms; the producer instead permutes the right tensor.
        graphs.append(int(np.sum(lv.transpose(np.argsort(spec["join"]))*rv)) % P)
    half.cache_clear()
    # Historical lower and crossed upper are 3 and 27 times the literal corners.
    lower, upper = base[4]
    @cache
    def omitted(left, j):
        fields = dual if left else ordinary
        corner = lower if left else upper.transpose(0,2,1,3)
        return ((-1)**j * alternate(corner, fields, (0,1,2), [i for i in range(4) if i != j])) % P
    @cache
    def middle(j, k):
        return ((-1)**j * alternate(omitted(False,k), ordinary, (0,1,2),
                                    [i for i in range(4) if i != j])) % P
    @cache
    def component(triple):
        return 81*sum(int(np.sum(omitted(True,i)*middle(j,k)))
                      for i,j,k in permutations(triple)) % P
    gram = np.einsum("aij,bji->ab", first, first)
    actual = {"4331": sum(component((i,3,3))*int(gram[i,0]) for i in range(4)) % P}
    if "3332" in shapes:
        actual["3332"] = sum(component(tuple(sorted((i,j,3))))*int(gram[i,j])
                             for i in range(4) for j in range(4)) % P
    omitted.cache_clear()
    middle.cache_clear()
    component.cache_clear()
    return graphs, actual


def determinant(rows, prime):
    a = [[int(x) % prime for x in row] for row in rows]
    result = 1
    for j in range(len(a)):
        found = next((i for i in range(j, len(a)) if a[i][j]), None)
        if found is None:
            return 0
        if found != j:
            result = -result
            a[j], a[found] = a[found], a[j]
        pivot = a[j][j]
        result = result*pivot % prime
        for i in range(j+1, len(a)):
            k = a[i][j]*pow(pivot, -1, prime) % prime
            a[i][j:] = [(x-k*y) % prime for x,y in zip(a[i][j:], a[j][j:])]
    return result


def run(shapes):
    matrices, base = inputs()
    records = {s: json.loads((HERE/f"trace-{s}.json").read_bytes()) for s in shapes}
    albert = json.loads((HERE/"actual-scalar.json").read_bytes())
    expected, plans, graphs, edges = {}, {}, [], {}
    for s in shapes:
        trace = records[s]
        plans[s] = prepare_traces(trace["recipes"], trace["column_heights"])
        rows = trace["rows"][:]
        start = len(graphs)
        for width in (3,4):
            ext = json.loads((HERE/f"cubic{width}-{s}.json").read_bytes())
            graphs.extend((width, spec) for spec in ext["additional_recipes"])
            rows.extend(ext["added_rows"])
        edges[s] = start, len(graphs)
        expected[s] = np.array(rows+[albert[s]["row"]])
    frames = {s: {seed:j for j,seed in enumerate(records[s]["point_seeds"])} for s in shapes}
    for seed in sorted(set().union(*(set(v) for v in frames.values()))):
        needed = [s for s in shapes if seed in frames[s]]
        rng = random.Random(seed)
        coefficients = [[rng.randrange(-3,4) for m in matrices] for _ in range(4)]
        first = np.stack([sum(c*m for c,m in zip(row,matrices)) % P for row in coefficients])
        specs = [spec for s in needed for spec in graphs[slice(*edges[s])]]
        cv, av = graph_values(first, base, specs, needed)
        offset = 0
        for s in needed:
            count = edges[s][1]-edges[s][0]
            actual = traces(first,*plans[s])+cv[offset:offset+count]+[av[s]]
            if not np.array_equal(actual, expected[s][:,frames[s][seed]]):
                bad = np.flatnonzero(np.asarray(actual) != expected[s][:,frames[s][seed]])
                raise ArithmeticError((s, seed, bad.tolist()))
            offset += count
    receipt = {}
    for s in shapes:
        cols = albert[s]["selected_points"]
        target = expected[s][:,cols]
        det = determinant(target, P)
        ext = json.loads((HERE/f"cubic4-{s}.json").read_bytes())
        det_boundary = determinant(expected[s][:-1, ext["selected_points"]], P)
        if det != albert[s]["minor_determinant"] or det_boundary != ext["minor_determinant"] or not det:
            raise ArithmeticError("Failed native determinants")
        receipt[s] = {"coefficients_compared": int(expected[s].size), "boundary_determinant": det_boundary,
                      "augmented_determinant": det, "rank": len(target)}
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", choices=("4331", "3332", "both"), default="both")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    values = run(("4331","3332") if args.shape == "both" else (args.shape,))
    if args.out:
        args.out.write_text(json.dumps(values, indent=2)+"\n")
    print(json.dumps(values), flush=True)
