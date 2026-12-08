"""Native degree-eleven boundaries by replacing a scalar in the Albert factor."""
import argparse
from functools import cache
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np

from albert_scalar import historical_corners
from cubic_boundaries import apply_axis, reduce
from trace_boundaries import HERE, assignment, generators, independent


def bracket(u, v, p):
    return reduce(u @ v - v @ u, p)


def cubic_direction(first, tangent, corners, omitted, p):
    """Derivative of the original symmetric nine-scalar in a four-matrix direction."""
    def column(values, pair, j):
        matrices, derivatives = pair
        labels = tuple(i for i in range(4) if i != j)
        previous = {(): values}
        # For three distinct tensor axes, deleting a last label gives a recursive
        # alternating sum. The transpose direction is formed after the colour bracket.
        for axis in range(3):
            current = {}
            for subset in combinations(labels, axis+1):
                result = np.zeros_like(values[0])
                differential = np.zeros_like(result)
                for pos, k in enumerate(subset):
                    parent, variation = previous[subset[:pos]+subset[pos+1:]]
                    sign = (-1)**(axis-pos)
                    result += sign*apply_axis(parent, matrices[k], axis, p)
                    differential += sign*apply_axis(parent, derivatives[k], axis, p)
                    if variation is not None:
                        differential += sign*apply_axis(variation, matrices[k], axis, p)
                current[subset] = reduce(result, p), reduce(differential, p)
            previous = current
        return tuple(((-1)**j)*t for t in previous[labels])
    @cache
    def end(left, j):
        if left:
            pairs = first.transpose(0,2,1), tangent.transpose(0,2,1)
            corner = corners[0]
        else:
            pairs = first, tangent
            corner = corners[1]
        return column((corner, None), pairs, j)
    @cache
    def mid(j, k):
        return column(end(False,k), (first,tangent), j)
    total = 0
    for i, j, k in permutations(omitted):
        left, dl = end(True,i)
        right, dr = mid(j,k)
        total += int(np.sum(dl*right)) + int(np.sum(left*dr))
    end.cache_clear()
    mid.cache_clear()
    return total % p


def run(shape, out, checkpoint):
    trace = json.loads((HERE/f"trace-{shape}.json").read_bytes())
    p = trace["prime"]
    base = [(v % p).astype(np.float64) for v in historical_corners()]
    matrices = generators()
    seeds = trace["point_seeds"]
    vals = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else []
    for seed in seeds[len(vals):]:
        x = (assignment(seed, matrices) % p).astype(np.float64)
        total = 0
        for i in range(4):
            for j in (range(i,4) if shape == "3332" else (0,)):
                tangent = np.array([bracket(x[i],bracket(x[j],v,p),p) +
                                    bracket(x[j],bracket(x[i],v,p),p) for v in x])
                omitted = (i, j, 3) if shape == "3332" else (i, 3, 3)
                factor = 2 if shape == "3332" and i != j else 1
                total += factor*cubic_direction(x, tangent, base, omitted, p)
        vals.append(total % p)
        new = checkpoint.with_suffix(".tmp")
        new.write_text(json.dumps(vals))
        new.replace(checkpoint)
        if len(vals) % 10 == 0:
            print(f"{len(vals)}/{len(seeds)} points", flush=True)
    rows = trace["rows"]
    for width in (3,4):
        rows.extend(json.loads((HERE/f"cubic{width}-{shape}.json").read_bytes())["added_rows"])
    a = np.array(rows+[vals])
    pivots = independent(a,p)
    cols = independent(a[pivots].T,p)
    record = {"shape": shape,"prime": p,"point_seeds": seeds,"row": vals,
              "previous_boundaries": len(rows),"rank_lower_bound": len(pivots),"selected_points": cols,
              "minor_determinant": int(nmod_mat(a[pivots][:,cols].tolist(),p).det())}
    out.write_text(json.dumps(record,separators=(",",":"))+"\n")
    print({k:record[k] for k in ("shape","rank_lower_bound","minor_determinant")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", choices=("4331","3332"), required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    args = parser.parse_args()
    run(args.shape, args.out, args.checkpoint)
