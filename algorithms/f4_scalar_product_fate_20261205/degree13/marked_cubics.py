"""Extend a native degree-thirteen predecessor frame with marked cubic graphs."""
import argparse
import gzip
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np

from marked_bank import HEIGHTS, IncrementalRank, P, assignment, generators
from marked_graphs import lower_openings, program_rows, programs
from marked_products import programs as product_programs, values as product_values
from marked_internal import one_program as internal_rows
from scipy.sparse import csr_matrix
from cubic_boundaries import corners


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def run(trace_path, extensions, width, count, seed, library, out, cross=False, bilinear=False, internal=False):
    trace = load(trace_path)
    if trace["shape"] != [4,3,3,3] or trace["prime"] != P:
        raise ValueError("Wrong trace-source sector")
    seeds = trace["point_seeds"]
    previous_rows = [np.array(trace["rows"], dtype=np.uint16)]
    del trace
    for path in extensions:
        extra = load(path)
        if (extra["point_seeds"] != seeds or extra["prime"] != P or
                extra["previous_rank"] != sum(len(v) for v in previous_rows)):
            raise ValueError("The previous source bank does not match")
        previous_rows.append(np.array(extra["rows"], dtype=np.uint16))
    previous = sum(len(v) for v in previous_rows)
    rank = IncrementalRank(312 * len(seeds), library)
    for block in previous_rows:
        for i in range(0, len(block), 96):
            sample = block[i:i+96]
            if rank.add(sample, range(len(sample))) != len(sample):
                raise ArithmeticError("Lost an original source")
    native = generators()
    first = [(assignment(s, native)%P).astype(np.float64) for s in seeds]
    lower, upper, exchange = corners(width, P)
    if cross and width != 4:
        raise ValueError("A crossed join requires four external arms")
    if internal:
        if cross or bilinear:
            raise ValueError("Internal marks use a single undecorated cubic join")
        joins = [(0,1,2)] if width==3 else [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
        sparse_native = csr_matrix(native.reshape(52,676))
        rng = random.Random(seed+1)
        patterns = programs(width,count,seed,HEIGHTS)
    elif bilinear:
        if cross:
            raise ValueError("The bilinear trial uses the original cubic corners")
        joins = [(0,1,2)] if width==3 else [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
        lower_rows = np.stack([lower.transpose(join).ravel() for join in joins])
        metrics = [np.einsum("mij,kji->km",native,x).astype(np.int64)%P for x in first]
        patterns = product_programs(width,count,seed,HEIGHTS)
        names = [{"lower_axes":list(join),"bilinear":kind}
                 for kind in ("closed_difference","single") for join in joins]
    else:
        opened, labels = lower_openings(width, lower, native, exchange if cross else None)
        if np.max(np.abs(opened.astype(np.float64)).sum(axis=1)) * (P-1) >= 2**53:
            raise ArithmeticError("A native colour dot exceeds exact binary64")
        names = [{"lower_axes":join,"marked_arm":arm,
                  **({"cross":list(pair)} if pair is not None else {})} for join,arm,pair in labels]
        patterns = programs(width,count,seed,HEIGHTS)
    recipes, rows = [], []
    for i, pattern in enumerate(patterns):
        if internal:
            free = [j for j in range(len(HEIGHTS)) if j not in pattern["marked_columns"]]
            pre = rng.choice(free)
            axes = [rng.randrange(width) for _ in range(HEIGHTS[pre])]
            names = [{"lower_axes":list(join),"marked_arm":arm,"precol":pre,"pre_axes":axes}
                     for join in joins for arm in sorted(set(axes))]
            blocks = [internal_rows(pattern,pre,axes,x,sparse_native,(lower,upper),joins,HEIGHTS)
                      for x in first]
        elif bilinear:
            blocks = [product_values(pattern,x,g,upper,lower_rows,HEIGHTS) for x,g in zip(first,metrics)]
        else:
            blocks = [program_rows(pattern,x,upper,opened,len(names),HEIGHTS) for x in first]
        fresh = np.concatenate(blocks,axis=1)
        before = len(rank.selected)
        rank.add(fresh, range(len(names)))
        for k in rank.selected[before:]:
            recipes.append({"width":width,"program_id":i,**pattern,**names[k]})
            rows.append(fresh[k].astype(np.uint16))
        if (i+1)%12 == 0:
            print(f"{i+1} programs: rank {len(rank.pivots)}", flush=True)
        if len(rank.pivots) >= 999:
            break
    if len(rank.pivots) > 999:
        raise ArithmeticError("Source character dimension exceeded")
    all_rows = np.concatenate(previous_rows + ([np.array(rows)] if rows else []))
    determinant = int(nmod_mat(all_rows[:,rank.pivots].tolist(), P).det())
    if not determinant:
        raise ArithmeticError("Singular source minor")
    record = {"shape":[4,3,3,3], "point_seeds":seeds, "prime":P, "width":width,
              "recipe_seed":seed, "programs_evaluated":i+1, "rank":len(all_rows),"cross":cross,
              "bilinear":bilinear,"internal":internal,
              "previous_rank":previous, "selected_columns":rank.pivots, "determinant":determinant,
              "recipes":recipes,"rows":[row.tolist() for row in rows]}
    out.write_bytes(gzip.compress(json.dumps(record,separators=(",",":")).encode(),mtime=0))
    print(f"native rank {len(all_rows)}, determinant {determinant}",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--append", type=Path, action="append", default=[])
    parser.add_argument("--width", type=int, choices=(3,4), required=True)
    parser.add_argument("--cross", action="store_true")
    parser.add_argument("--bilinear", action="store_true")
    parser.add_argument("--internal", action="store_true")
    parser.add_argument("--count", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.trace,args.append,args.width,args.count,args.seed,args.library,args.out,
        args.cross,args.bilinear,args.internal)
