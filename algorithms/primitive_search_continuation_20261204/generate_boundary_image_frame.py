#!/usr/bin/env python3
"""Use a complete target-identity coordinate minor during image saturation.

All literal identity and differential polynomials are retained. Only the
rank-selection coordinate frame changes; the final certificate is again an
actual coefficient minor in the universal trace basis.
"""
import argparse
import gzip
import json
from pathlib import Path

import generate_boundary_image as full


def run(previous,target,output,limit):
    bank=json.loads(gzip.decompress(target.read_bytes()))
    preceding=json.loads(gzip.decompress(previous.read_bytes()))
    assert bank["passed"] and preceding["passed"]
    assert bank["rank"]==preceding["rank"] and bank["weight"]==preceding["weight"]
    assert bank["length"]==preceding["length"]+2
    coordinates={full.native.decoded(word) for word in bank["minor"]["coordinate_words"]}
    class TargetFrameRowSpace(full.RowSpace):
        def add(self,row):
            return super().add({word:value for word,value in row.items() if word in coordinates})
    full.RowSpace=TargetFrameRowSpace
    result=full.run(previous,output,limit)
    result["target_identity_frame"]={"sha256":full.native.sha256(target),
        "coefficient_coordinates":len(coordinates),
        "all_literal_polynomial_rows_retained":True,
        "selection_frame_is_a_complete_target_identity_minor":True}
    result["source_sha256"][Path(__file__).name]=full.native.sha256(__file__)
    full.native.save_json(output,result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous",type=Path,required=True)
    parser.add_argument("--target",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--limit",type=int,default=20000)
    args=parser.parse_args()
    if not run(args.previous,args.target,args.output,args.limit)["passed"]:
        raise SystemExit(2)
