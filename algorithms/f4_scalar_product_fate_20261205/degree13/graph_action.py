"""Evaluate the native integer numerators for a degree-thirteen cubic source bank."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from marked_bank import HEIGHTS, P, PAIRS, assignment, generators
from exact_action import graph_columns, group_records, make_corners
from trace_boundaries import POINT_SEED, independent


def commutator_coordinates(first, native, pivots, inverse):
    rows = [(first[i] @ first[j] - first[j] @ first[i]).ravel() for i,j in PAIRS]
    bracket = np.array(rows) % P
    coefficients = bracket[:,pivots] @ inverse % P
    if not np.array_equal(coefficients @ native.reshape(52,676) % P, bracket):
        raise ArithmeticError("The commutator left the native colour basis")
    return coefficients.ravel()


def run(path, point_count, checkpoint, out, start, stop):
    raw = path.read_bytes()
    packet = json.loads(gzip.decompress(raw))
    width = packet["width"]
    subset = packet["recipes"][start:stop]
    if not subset:
        raise ValueError("The chosen source range is empty")
    groups = group_records([(width, {"recipes":subset})])
    native, bases = generators(), make_corners()
    denominator = bases[width][2]
    columns = independent(native.reshape(52,676).T, P)
    inverse = np.array(nmod_mat(native.reshape(52,676)[:,columns].tolist(), P).inv().tolist(),
                       dtype=np.int64)
    source = np.array(packet["rows"][start:stop], dtype=np.int64)
    by_seed = {seed:i for i,seed in enumerate(packet["point_seeds"])}
    seeds = list(range(POINT_SEED, POINT_SEED+point_count))
    key = {"packet_sha256":sha256(raw).hexdigest(),"point_seeds":seeds,"start":start,
           "stop":start+len(subset),"denominator":denominator}
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**key,"columns":[]}
    if {k:saved[k] for k in key} != key:
        raise ValueError("Checkpoint input or source range changed")
    for seed in seeds[len(saved["columns"]):]:
        x = assignment(seed,native)
        if all(r.get("gram_dressing") == [3,3,3,2] for r in subset):
            gram = np.einsum("ij,kji->k",x[0],x)
            values = [0]*len(subset)
            for k in range(4):
                permutation = list(range(4))
                permutation[3],permutation[k] = permutation[k],permutation[3]
                lower = graph_columns(x[permutation],bases,groups,(4,4,3))
                factor = int(gram[k])*(1 if k==3 else -1)
                values = [v+factor*f for v,f in zip(values,lower)]
        elif all(r.get("bilinear") == "closed_difference" for r in subset):
            # Tr([Xi,Xj] Xk) equals Tr([Xj,Xk] Xi) by cyclicity at every assignment.
            values = [0]*len(subset)
        elif any("cross" in r or "precol" in r or "gram_dressing" in r or "bilinear" in r for r in subset):
            raise ValueError("This input mixes unsupported cubic source constructions")
        else:
            values = graph_columns(x,bases,groups,HEIGHTS)
        if seed in by_seed:
            j = by_seed[seed]
            brackets = commutator_coordinates(x,native,columns,inverse)
            wanted = source[:,312*j:312*(j+1)] @ brackets % P * denominator % P
            if list(wanted) != [v % P for v in values]:
                raise ArithmeticError("Exact differential disagrees with native source openings")
        saved["columns"].append(values)
        if len(saved["columns"])%3 == 0 or len(saved["columns"]) == len(seeds):
            tmp = checkpoint.with_suffix(".tmp")
            tmp.write_text(json.dumps(saved,separators=(",",":")))
            tmp.replace(checkpoint)
        if len(saved["columns"])%10 == 0:
            print(f'{len(saved["columns"])}/{len(seeds)} native integer columns',flush=True)
    result = {**key,"rows":list(zip(*saved["columns"]))}
    out.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--points", type=int, default=180)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.source,args.points,args.checkpoint,args.out,args.start,args.stop)
