"""Native evaluation of all three actual scalar images of the marked middle product."""
import argparse
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from albert_scalar import historical_corners
from cubic_boundaries import alt_column, reduce
from trace_boundaries import assignment, generators


def values(first,base,polys,p):
    target_triples={tuple(u) for s in polys for _,u,_ in s["terms"]}
    def alt(v,x,k):
        return (-1)**k*alt_column(v,[x[i] for i in range(4) if i!=k],(0,1,2),p)
    left=np.stack([alt(base[0],first.transpose(0,2,1),i).ravel() for i in range(4)])
    right=[alt(base[1],first,i) for i in range(4)]
    native={}
    for j,k in sorted({(j,k) for t in target_triples for _,j,k in permutations(t)}):
        mid=alt(right[k],first,j)
        vals=reduce(left@mid.ravel(),p)
        native.update({(i,j,k):int(v) for i,v in enumerate(vals)})
    scalar={t:sum(native[o] for o in permutations(t))%p for t in target_triples}
    gram=np.einsum("mij,nji->mn",first,first).astype(np.int64)%p
    return [sum(c*scalar[tuple(omitted)]*int(gram[tuple(g)])*int(gram[tuple(h)])
                for c,omitted,(g,h) in s["terms"])%p for s in polys]


def calculate(count,prime):
    formula=json.loads((HERE.parent/"substitution.json").read_bytes())["highest_sectors"]
    native=generators()
    base=[(v%prime).astype(np.float64) for v in historical_corners()]
    seeds=list(range(20261205000,20261205000+count))
    rows=[values((assignment(s,native)%prime).astype(np.float64),base,formula,prime) for s in seeds]
    return {"prime":prime,"point_seeds":seeds,"shapes":[v["shape"] for v in formula],
            "rows":[list(row) for row in zip(*rows)]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points",type=int,default=180)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=calculate(args.points,1009)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print([(s,v[:3]) for s,v in zip(result["shapes"],result["rows"])])
