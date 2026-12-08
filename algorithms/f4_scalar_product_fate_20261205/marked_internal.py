"""One complete flavour column before the marked jet on a native cubic graph."""
import argparse
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

from cubic_boundaries import alt_column, corners
from marked_graphs import orientations, programs
from marked_trace import HEIGHTS, P, SEEDS
from trace_boundaries import assignment, generators, independent


def one_program(prog, precol, left_axes, first, native, corners_pair, joins, heights=HEIGHTS):
    low,up=corners_pair
    marks,order,axes=prog["marked_columns"],prog["order"],prog["axes"]
    low_matrices=first.transpose(0,2,1)
    left=[alt_column(low.transpose(join),low_matrices,left_axes,P) for join in joins]
    arms=sorted(set(left_axes))
    lflat=[(np.moveaxis(l,arm,0).reshape(26,-1),arm) for l in left for arm in arms]
    prefix=up
    for col,cols in zip(order,axes):
        if col not in marks and col!=precol:
            prefix=alt_column(prefix,first,cols,P)
    table=np.zeros((len(lflat),6,52),dtype=np.int64)
    for pair,sign,labels in orientations(marks, heights):
        right=prefix
        for col,cols in zip(order,axes):
            if col in marks and cols:
                right=alt_column(right,[first[i] for i in labels[col]],cols,P)
        rflat={arm:np.ascontiguousarray(np.moveaxis(right,arm,0).reshape(26,-1)) for arm in arms}
        for j,(l,arm) in enumerate(lflat):
            coefficient=(l @ rflat[arm].T).astype(np.int64) % P
            table[j,pair] += sign*(native @ coefficient.ravel())
    return table.reshape(len(lflat),312)%P


def run(trace,extensions,width,count,seed,out):
    previous=trace["rows"][:]
    for ext in extensions:
        if ext["previous_rank"]!=len(previous):
            raise ValueError("Wrong marked source frame")
        previous.extend(ext["rows"])
    rows=np.array(previous); base=len(rows)
    lo,up,_=corners(width,P)
    matrices=generators()
    first=[(assignment(s,matrices)%P).astype(np.float64) for s in SEEDS]
    native=csr_matrix(matrices.reshape(52,676))
    joins=[(0,1,2)] if width==3 else [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
    rng=random.Random(seed+1)
    selected=[]
    for n,prog in enumerate(programs(width,count,seed)):
        free=[i for i in range(4) if i not in prog["marked_columns"]]
        precol=rng.choice(free)
        left_axes=[rng.randrange(width) for _ in range(HEIGHTS[precol])]
        blocks=[one_program(prog,precol,left_axes,x,native,(lo,up),joins) for x in first]
        all_rows=np.vstack((rows,np.concatenate(blocks,axis=1)))
        keep=independent(all_rows,P)
        arms=sorted(set(left_axes))
        for k in keep[len(rows):]:
            j,a=divmod(k-len(rows),len(arms))
            selected.append({"program_id":n,**prog,"precol":precol,"pre_axes":left_axes,
                             "lower_axes":joins[j],"marked_arm":arms[a]})
        rows=all_rows[keep]
        if n%10==9 or len(rows)==315:
            print(f"{n+1}/{count} programs, rank {len(rows)}",flush=True)
        if len(rows)>=315:
            if len(rows)>315:
                raise ArithmeticError("Character bound exceeded")
            break
    cols=independent(rows.T,P)
    det=int(nmod_mat(rows[:,cols].tolist(),P).det())
    result={"kind":"internal_mark","width":width,"seeds":SEEDS,"prime":P,"count":count,
            "recipe_seed":seed,"previous_rank":base,"rank":len(rows),"recipes":selected,
            "rows":rows[base:].tolist(),"cols":cols,"determinant":det}
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("width","previous_rank","rank","determinant")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--append",type=Path,action="append",default=[])
    parser.add_argument("--width",type=int,choices=(3,4),required=True)
    parser.add_argument("--count",type=int,default=60)
    parser.add_argument("--seed",type=int,default=20261205310)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(json.loads(args.trace.read_bytes()),[json.loads(p.read_bytes()) for p in args.append],
        args.width,args.count,args.seed,args.out)
