"""Pack the independently replayable degree-thirteen scalar evaluation frame."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat
from trace_bank import HEIGHTS, P
from trace_boundaries import independent


def build(trace, extensions, actual, out):
    p = json.loads(trace.read_bytes())
    seeds = p["point_seeds"]
    if p["prime"]!=P or p["column_heights"]!=list(HEIGHTS):
        raise ValueError("Wrong trace sector")
    recipes = [{"width":0,"traces":t} for t in p["recipes"]]
    rows = list(p["rows"])
    for path in extensions:
        ext = json.loads(path.read_bytes())
        if ext["trace_frame"]!=seeds or ext["previous_rank"]!=len(rows) or ext["shape"]!="4333":
            raise ValueError("Discontinuous cubic extension")
        recipes.extend({"width":ext["width"],**r} for r in ext["additional_recipes"])
        rows.extend(ext["added_rows"])
    value = json.loads(actual.read_bytes())
    if seeds!=value["point_seeds"] or value["prime"]!=P:
        raise ValueError("Different native scalar points")
    actual_row = value["rows"][value["shapes"].index([4,3,3,3])]
    def minor(entries):
        a = np.array(entries)
        columns = independent(a.T,P)
        if len(columns)!=len(entries):
            raise ArithmeticError("Dependent native scalar rows")
        return {"rank":len(columns),"columns":columns,
                "determinant":int(nmod_mat(a[:,columns].tolist(),P).det())}
    result = {"prime":P,"shape":[4,3,3,3],"point_seeds":seeds,"recipes":recipes,"rows":rows,
              "boundary_minor":minor(rows),"actual_shapes":value["shapes"],"actual_rows":value["rows"],
              "augmented_minor":minor(rows+[actual_row])}
    out.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    print([(k,result[k]["rank"],result[k]["determinant"]) for k in ("boundary_minor","augmented_minor")])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--append",type=Path,action="append",required=True)
    parser.add_argument("--actual",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    build(args.trace,args.append,args.actual,args.out)
