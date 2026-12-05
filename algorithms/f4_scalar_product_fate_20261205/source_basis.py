"""A square original-coordinate minor for the full one-marked scalar source."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np

from cubic_boundaries import corners
from marked_graphs import lower_openings, program_rows
from marked_trace import P
from trace_boundaries import HERE, assignment, generators, independent


def evaluate_graphs(recipes,seeds,matrices):
    values=[]
    for width in (3,4):
        specs=[v for v in recipes if v["width"]==width]
        if not specs:
            continue
        lo,upper,_=corners(width,P)
        sparse,names=lower_openings(width,lo,matrices)
        blocks=[]
        for seed in seeds:
            first=(assignment(seed,matrices)%P).astype(np.float64)
            evaluated={}
            rows=[]
            for r in specs:
                n=r["program_id"]
                if n not in evaluated:
                    evaluated[n]=program_rows(r,first,upper,sparse,len(names))
                i=names.index((r["lower_axes"],r["marked_arm"],None))
                rows.append(evaluated[n][i])
            blocks.append(np.array(rows))
        values.append(np.concatenate(blocks,axis=1))
    return np.vstack(values)


def build(trace,graph_packets,folder):
    seeds=trace["seeds"]
    recipes=[{"width":0,"traces":r} for r in trace["recipes"]]
    graphs=[{"width":g["width"],**r} for g in graph_packets for r in g["recipes"]]
    recipes.extend(graphs)
    if len(recipes)!=315:
        raise ArithmeticError("The character-complete source needs 315 cochains")
    rows=np.vstack([np.array(trace["rows"]),evaluate_graphs(graphs,seeds,generators())])
    cols=independent(rows.T,P)
    if len(cols)!=315:
        raise ArithmeticError(("The combined native frame failed",len(cols)))
    square=rows[:,cols]
    determinant=int(nmod_mat(square.tolist(),P).det())
    raw=square.astype("<u2").tobytes()
    folder.mkdir(exist_ok=True)
    (folder/"source-minor.u16.gz").write_bytes(gzip.compress(raw,mtime=0))
    record={"shape":[4,3,3,1],"prime":P,"seeds":seeds,"dimension":315,
            "frame":"zero-based seed * 312 + lexicographic marked-pair * 52 + native colour",
            "selected_columns":cols,"determinant":determinant,
            "minor_raw_sha256":sha256(raw).hexdigest(),"recipes":recipes}
    (folder/"source-basis.json.gz").write_bytes(gzip.compress(
        (json.dumps(record,separators=(",",":"))+"\n").encode(),mtime=0))
    print({"source_rank":len(cols),"determinant":determinant,
           "coordinates_by_seed":[sum(c//312==j for c in cols) for j in range(len(seeds))]})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--append",type=Path,action="append",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    build(json.loads(args.trace.read_bytes()),[json.loads(p.read_bytes()) for p in args.append],args.out)
