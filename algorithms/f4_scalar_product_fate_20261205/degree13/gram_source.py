"""Dress native (3,3,3,2) marked cochains by the scalar trace bilinear."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from marked_bank import P, PAIRS, IncrementalRank, assignment, generators
from marked_halves import source_frame
from marked_graphs import lower_openings, program_rows, programs
from cubic_boundaries import corners

HEIGHTS = (4,4,3)


def orbits(first):
    gram = np.einsum("aij,bji->ab",first,first).astype(np.int64) % P
    for m in range(4):
        perm = list(range(4))
        perm[3],perm[m] = perm[m],perm[3]
        pair_action = [(PAIRS.index(tuple(sorted((perm[i],perm[j])))),
                        1 if perm[i] < perm[j] else -1) for i,j in PAIRS]
        factor = int(gram[0,m]) * (1 if m == 3 else -1)
        yield first[perm],pair_action,factor


def evaluate(pattern, transforms, upper, openings, names):
    dressed = np.zeros((len(names),6,52),dtype=np.int64)
    for first, pair_action, factor in transforms:
        result = program_rows(pattern,first,upper,openings,len(names),HEIGHTS).reshape(-1,6,52)
        for src,(dst,sign) in enumerate(pair_action):
            dressed[:,dst] += (factor*sign)*result[:,src]
    return dressed.reshape(len(names),312)%P


def run(paths, width, count, seed, library, out):
    seeds,previous,pivots = source_frame(paths)
    rank = IncrementalRank(previous.shape[1],library)
    for i in range(0,len(previous),96):
        block = previous[i:i+96]
        if rank.add(block,range(len(block))) != len(block):
            raise ArithmeticError("Original source bank lost rank")
    native = generators()
    transforms = [list(orbits((assignment(s,native)%P).astype(np.float64))) for s in seeds]
    lower,upper,_ = corners(width,P)
    openings, names = lower_openings(width,lower,native)
    samples,selected = [],[]
    for n,pattern in enumerate(programs(width,count,seed,HEIGHTS)):
        sample = np.concatenate([evaluate(pattern,g,upper,openings,names) for g in transforms],axis=1)
        start=len(rank.selected)
        rank.add(sample,range(len(names)))
        for k in rank.selected[start:]:
            join,arm,_ = names[k]
            selected.append({"width":width,"program_id":n,**pattern,"lower_axes":join,
                             "marked_arm":arm,"gram_dressing":[3,3,3,2]})
            samples.append(sample[k].astype(np.uint16))
        if (n+1)%10 == 0:
            print(f"{n+1} programs: {len(rank.pivots)} native sources",flush=True)
        if len(rank.pivots)>=999:
            break
    all_rows=np.vstack((previous,*samples))
    determinant=int(nmod_mat(all_rows[:,rank.pivots].tolist(),P).det())
    if len(all_rows)>999 or not determinant:
        raise ArithmeticError("Invalid native source rank")
    packet={"shape":[4,3,3,3],"prime":P,"width":width,"recipe_seed":seed,"programs_evaluated":n+1,
            "point_seeds":seeds,"previous_rank":len(previous),"rank":len(all_rows),"determinant":determinant,
            "selected_columns":rank.pivots,"recipes":selected,"rows":[v.tolist() for v in samples]}
    out.write_bytes(gzip.compress(json.dumps(packet,separators=(",",":")).encode(),mtime=0))
    print(f"native rank {len(all_rows)}, determinant {determinant}",flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet",type=Path,action="append",required=True)
    parser.add_argument("--width",type=int,choices=(3,4),required=True)
    parser.add_argument("--count",type=int,required=True)
    parser.add_argument("--seed",type=int,required=True)
    parser.add_argument("--library",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(args.packet,args.width,args.count,args.seed,args.library,args.out)
