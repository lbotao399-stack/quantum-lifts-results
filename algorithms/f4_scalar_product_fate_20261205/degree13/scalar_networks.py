"""Literal unmarked networks with all four distinct arms in each alternating column."""
import argparse
import gzip
import json
from itertools import combinations
from pathlib import Path

from flint import nmod_mat
import numpy as np

from trace_bank import P, assignment, generators
from trace_boundaries import independent
from cubic_boundaries import alt_column, apply_axis, corners, reduce

HERE=Path(__file__).resolve().parent
JOINS=((0,1,2,3),(0,2,1,3),(0,2,3,1))
CROSSES=(None,*combinations(range(4),2))


def recipes():
    return [(n,arm,join,pair) for n in range(4) for arm in range(4) for join in JOINS for pair in CROSSES]


def evaluate(first,base):
    lower,upper,exchange=base
    dual=first.transpose(0,2,1)
    left=[lower]
    right=[upper]
    for _ in range(3):
        left.append(alt_column(left[-1],dual,(0,1,2,3),P))
        right.append(alt_column(right[-1],first,(0,1,2,3),P))
    result=[]
    for n in range(4):
        joined=np.stack([right[3-n].transpose(join).ravel() for join in JOINS])
        for arm in range(4):
            raw=apply_axis(left[n],dual[0],arm,P)
            graphs=[raw.ravel()]
            for axes in CROSSES[1:]:
                moved=np.moveaxis(raw,axes,(0,1))
                transformed=reduce(exchange.T@moved.reshape(676,676),P).reshape(moved.shape)
                graphs.append(np.moveaxis(transformed,(0,1),axes).ravel())
            result.extend((joined@np.stack(graphs).T).astype(np.int64).ravel()%P)
    return result


def run(packet,out,checkpoint):
    data=json.loads(gzip.decompress(packet.read_bytes()))
    rows=data["rows"]+[data["actual_rows"][data["actual_shapes"].index([4,3,3,3])]]
    before=len(rows)
    base=corners(4,P)
    native=generators()
    seeds=data["point_seeds"]
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else []
    for seed in seeds[len(saved):]:
        saved.append(list(map(int,evaluate((assignment(seed,native)%P).astype(float),base))))
        if len(saved)%5==0:
            tmp=checkpoint.with_suffix(".tmp")
            tmp.write_text(json.dumps(saved,separators=(",",":")))
            tmp.replace(checkpoint)
    added=np.array(saved).T
    bank=np.vstack((np.array(rows),added))
    pivots=independent(bank,P)
    new=[i-before for i in pivots[before:]]
    cols=independent(bank[pivots].T,P)
    determinant=int(nmod_mat(bank[pivots][:,cols].tolist(),P).det())
    if len(pivots)>174 or len(pivots)<before:
        raise ArithmeticError("Unmarked scalar rank violates its bounds")
    result={"shape":[4,3,3,3],"point_seeds":seeds,"prime":P,"candidates":len(added),
            "recipes":[recipes()[i] for i in new],"rows":added[new].tolist(),
            "rank":len(pivots),"selected_columns":cols,"determinant":determinant}
    out.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    print(f'{len(added)} fully alternating networks, rank {len(pivots)}, determinant {determinant}')


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame",type=Path,default=HERE/"scalar-frame.json.gz")
    parser.add_argument("--checkpoint",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(args.frame,args.out,args.checkpoint)
