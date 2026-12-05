"""Evaluate all six marked pairs and 52 native colours in one-marked cubic graphs."""
import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix, vstack

from cubic_boundaries import alt_column, corners
from marked_trace import HEIGHTS, P, PAIRS, SEEDS
from trace_boundaries import assignment, generators, independent, parity


def lower_openings(width, lower, matrices, exchange=None):
    if width == 3:
        pairings = [(0,1,2)]
    else:
        pairings = [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
    openings,names = [],[]
    for join in pairings:
        value = lower.transpose(join)
        for arm in range(width):
            moved = np.moveaxis(value,arm,0)
            flat = moved.reshape(26,-1)
            vectors = []
            for matrix in matrices:
                acted = csr_matrix(matrix.T) @ flat
                native = np.moveaxis(acted.reshape(moved.shape),0,arm)
                vectors.append(csr_matrix(np.rint(native).astype(np.int32).reshape(1,-1)))
            raw = vstack(vectors,format="csr")
            if exchange is None:
                openings.append(raw)
                names.append((list(join),arm,None))
                continue
            for pair in combinations(range(width),2):
                order = (*pair,*(i for i in range(width) if i not in pair))
                perm = np.arange(26**4).reshape((26,)*4).transpose(order).ravel()
                source = raw[:,perm].reshape((52*676,676)).tocsr()
                # One block per open colour, with the two crossed arms as its rows.
                transformed = vstack([exchange.T @ source[j*676:(j+1)*676]
                                      for j in range(52)],format="csr")
                transformed.data %= P
                transformed.eliminate_zeros()
                new = transformed.reshape((52,26**4)).tocsr()[:,np.argsort(perm)]
                openings.append(new)
                names.append((list(join),arm,pair))
    return vstack(openings,format="csr"),names


def programs(width, count, seed, heights=HEIGHTS):
    rng = random.Random(seed)
    pairs = [ij for ij in combinations_with_replacement(range(len(heights)),2)
             if ij[0] != ij[1] or heights[ij[0]]>=2]
    for j in range(count):
        marked = pairs[j%len(pairs)]
        # Whole epsilon columns come first, maximizing shared work between mark labels.
        untouched = [i for i in range(len(heights)) if i not in marked]
        touched = sorted(set(marked))
        rng.shuffle(untouched)
        rng.shuffle(touched)
        order = untouched+touched
        axes = [[rng.randrange(width) for _ in range(heights[i]-marked.count(i))] for i in order]
        yield {"marked_columns":list(marked),"order":order,"axes":axes}


def orientations(marked, heights=HEIGHTS):
    first,second = marked
    for i in range(heights[first]):
        for j in range(heights[second]):
            if i==j or (first==second and i>j):
                continue
            selected = [[] for _ in heights]
            selected[first].append(i)
            selected[second].append(j)
            labels = [tuple(a for a in range(n) if a not in fixed)
                      for n,fixed in zip(heights,selected)]
            sign = 1 if i<j else -1
            for fixed,remaining in zip(selected,labels):
                sign *= parity(tuple(fixed)+remaining)
            yield PAIRS.index(tuple(sorted((i,j)))), sign, labels


def program_rows(prog, first, upper, lower, num_open, heights=HEIGHTS):
    order, axes, marked = prog["order"], prog["axes"], prog["marked_columns"]
    prefix = upper
    for col,arms in zip(order,axes):
        if col in marked:
            break
        prefix = alt_column(prefix,first,arms,P)
    table = np.zeros((num_open,6,52),dtype=np.int64)
    for pair,sign,labels in orientations(marked, heights):
        right = prefix
        for col,arms in zip(order,axes):
            if col in marked and arms:
                right = alt_column(right,[first[i] for i in labels[col]],arms,P)
        # Each dot has at most 26^4 terms. The integer lower tensor already contains
        # the native marked generator; its unreduced entries are bounded before use.
        value = lower @ right.ravel()
        if not np.array_equal(value,np.rint(value)):
            raise ArithmeticError("Nonintegral open colours")
        table[:,pair] += sign * value.reshape(num_open,52).astype(np.int64)
    return table.reshape(num_open,312) % P


def extend(trace, extensions, width, count, seed, out, cross=False):
    baseline = trace["rows"][:]
    seeds = trace["seeds"]
    for ext in extensions:
        if ext["previous_rank"] != len(baseline) or ext["seeds"] != seeds:
            raise ArithmeticError("Invalid marked extension")
        baseline.extend(ext["rows"])
    previous = len(baseline)
    rows = np.array(baseline,dtype=np.int64)
    native = generators()
    lo,up,exchange = corners(width,P)
    lower,opening_names = lower_openings(width,lo,native,exchange if cross else None)
    # Use integer sparse coefficients and integral binary64. The absolute row norm
    # bounds every intermediate sum, including before cancellation.
    bound = int(np.max(abs(lower.astype(np.float64)).sum(axis=1)))*(P-1)
    if bound >= 2**53:
        raise ArithmeticError("Opened cubic contraction exceeds the arithmetic bound")
    first = [(assignment(s,native)%P).astype(np.float64) for s in seeds]
    tested, selected = 0,[]
    for n,prog in enumerate(programs(width,count,seed)):
        blocks = [program_rows(prog,x,up,lower,len(opening_names)) for x in first]
        fresh = np.concatenate(blocks,axis=1)
        candidates = np.vstack((rows,fresh))
        # Retained rows came first and are independent.
        which = independent(candidates,P)
        for j in which[len(rows):]:
            join,arm,pair = opening_names[j-len(rows)]
            selected.append({"program_id":n,**prog,"lower_axes":join,"marked_arm":arm,
                             **({"cross":list(pair)} if pair is not None else {})})
        rows = candidates[which]
        tested += len(opening_names)
        if n%10==9 or len(rows)==315:
            print(f"{n+1}/{count} programs, rank {len(rows)}",flush=True)
        if len(rows)==315:
            break
        if len(rows)>315:
            raise ArithmeticError("Source dimension bound violated")
    cols = independent(rows.T,P)
    det = int(nmod_mat(rows[:,cols].tolist(),P).det())
    result = {"prime":P,"seeds":seeds,"width":width,"count":count,"recipe_seed":seed,
              "previous_rank":previous,"rank":len(rows),"evaluated":tested,
              "absolute_dot_bound":bound,"recipes":selected,"rows":rows[previous:].tolist(),
              "cols":cols,"determinant":det}
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("width","previous_rank","rank","determinant")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--append",type=Path,action="append",default=[])
    parser.add_argument("--width",type=int,choices=(3,4),required=True)
    parser.add_argument("--count",type=int,default=72)
    parser.add_argument("--seed",type=int,default=2026120572)
    parser.add_argument("--cross",action="store_true")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    extend(json.loads(args.trace.read_bytes()),[json.loads(p.read_bytes()) for p in args.append],
           args.width,args.count,args.seed,args.out,args.cross)
