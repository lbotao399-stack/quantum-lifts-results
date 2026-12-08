"""Compute a complete native SU correction kernel and its incoming page images with sparse rational rows."""
import argparse
import fcntl
from hashlib import sha256
from itertools import accumulate as partial_sums
from pathlib import Path

from flint import fmpq

from correction_system import HERE, native_interval
from native_fibre import arrow
from pipeline import encoded, frame, save, step
from sparse_equations import accumulate, eliminate
from trace_relations import TraceSpace


def composition(rows, vectors):
    product = []
    for row in rows:
        values = {}
        for j, c in row.items():
            for k, d in vectors[j].items():
                accumulate(values, k, c*d)
        product.append(values)
    return product


def pack(rows, width):
    return {"shape": [len(rows), width],
            "entries": [[i, j, str(c)] for i, r in enumerate(rows) for j, c in sorted(r.items())]}


def load_rows(data):
    rows = [{} for _ in range(data["shape"][0])]
    for i, j, c in data["entries"]:
        rows[i][j] = fmpq(c)
    return rows


def space_receipt(space):
    h = sha256()
    for w in space.all_words:
        h.update(encoded([w, [[i, str(c)] for i, c in sorted(space.finite[w])]]))
    return {"contents": space.contents, "formal": len(space.all_words), "finite": len(space.basis),
            "basis_sha256": sha256(encoded(space.basis)).hexdigest(), "coordinates_sha256": h.hexdigest()}


def minor_receipt(minor):
    return {"rank": len(minor),
            "pivots_sha256": sha256(encoded([[i, j, str(v)] for i, j, v in minor])).hexdigest()}


def run(repository, colours, weight, length, folder):
    if colours < 3:
        raise ValueError("Supply at least three SU colours")
    interval = native_interval(weight, length)
    target = [x["weight"] for x in interval].index(list(weight))
    sources, targets = [], []
    manifest = frame(repository)
    code = [HERE / (n+".py") for n in ("sparse_fibre", "sparse_equations", "trace_relations", "native_fibre",
                                         "correction_system", "fan_action", "fan_moments")]
    code.extend(HERE.parent/"charge_fibre_discovery_20261205"/(n+".py") for n in ("pipeline", "review"))
    contract = {"colours": colours, "weight": weight, "length": length, "manifest": manifest,
                "code": {p.name: sha256(p.read_bytes()).hexdigest() for p in code}}
    for g, item in enumerate(interval):
        sources.append(TraceSpace(colours, item["weight"], item["source_length"]))
        targets.append(TraceSpace(colours, item["weight"], item["target_length"]))
        print("grade", g, len(sources[-1].basis), len(targets[-1].basis), flush=True)
    s = [0, *partial_sums(len(v.basis) for v in sources)]
    t = [0, *partial_sums(len(v.basis) for v in targets)]
    rows = [{} for _ in range(t[-1])]
    action_ranks = []
    for i, dest in enumerate(targets):
        for j, source in enumerate(sources[:i+1]):
            if not source.all_words:
                continue
            a = step(folder, f"Q{i-j}-{j}", contract, lambda: arrow(source, dest, i-j, colours))
            finite = load_rows(a["finite"])
            if source.basis and dest.basis:
                piv, _, _ = eliminate(finite, len(source.basis), chart=False)
                action_ranks.append({"source_grade": j, "target_grade": i, **minor_receipt(piv)})
            for k, r in enumerate(finite):
                rows[t[i]+k].update((s[j]+l, c) for l, c in r.items())
    complete, free, homogeneous = eliminate(rows, s[-1])
    next_space = TraceSpace(colours, weight, length+1)
    outgoing = load_rows(step(folder, "outgoing-Q0", contract,
                              lambda: arrow(targets[target], next_space, 0, colours))["finite"])
    _, classical_free, cycles = eliminate(outgoing, len(targets[target].basis))
    boundaries = []
    previous_basis, previous_rank = [{} for _ in targets[target].basis], 0
    for order in range(target+1):
        start = target-order
        def restrict(first, last):
            return [{j-s[start]: c for j, c in r.items() if s[start] <= j < s[target+1]}
                    for r in rows[t[first]:t[last]]]
        earlier, parent_free, parents = eliminate(restrict(start, target), s[target+1]-s[start])
        images = composition(restrict(target, target+1), parents)
        image_minor, _, _ = eliminate(images, len(parent_free), chart=False)
        pivots = [j for _, j, _ in image_minor]
        image = [{k: r[j] for k, j in enumerate(pivots) if j in r} for r in images]
        if any(composition(outgoing, image)):
            raise ArithmeticError("A lower-equation solution produced a nonclosed target")
        combined = [dict(r) for r in image]
        for row, older in zip(combined, previous_basis, strict=True):
            row.update((k+len(pivots), c) for k, c in older.items())
        joint, _, _ = eliminate(combined, len(pivots)+previous_rank, chart=False)
        if len(joint) != len(pivots):
            raise ArithmeticError("A verified earlier image is absent from the next page")
        boundaries.append({"order": order, "lower_equations": minor_receipt(earlier),
                           "parent_freedom": len(parent_free), "rank": len(pivots)-previous_rank,
                           "cumulative_rank": len(pivots), "image_basis": pack(image, len(pivots))})
        previous_basis, previous_rank = image, len(pivots)
    result = {"group": f"SU({colours})", "interval": interval, "target_grade": target,
              "sources": [space_receipt(x) for x in sources], "targets": [space_receipt(x) for x in targets],
              "action_ranks": action_ranks, "native_equations": minor_receipt(complete),
              "free_columns": free, "homogeneous": pack(homogeneous, len(free)),
              "classical_cycles": pack(cycles, len(classical_free)), "incoming": boundaries}
    if target == len(interval)-1:
        result["terminal_class_dimensions"] = [len(classical_free)-b["cumulative_rank"] for b in boundaries]
    save(folder/"result.json", encoded(result))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--colours", required=True, type=int)
    p.add_argument("--weight", nargs=5, required=True, type=int)
    p.add_argument("--length", required=True, type=int)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with (a.out/"run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        answer = run(a.repository.resolve(), a.colours, a.weight, a.length, a.out)
    print("full rank", answer["native_equations"]["rank"], "free", len(answer["free_columns"]), flush=True)
