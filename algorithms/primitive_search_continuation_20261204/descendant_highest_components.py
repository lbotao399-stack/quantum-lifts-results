#!/usr/bin/env python3
"""Resolve all parent lowering images into their compact highest components."""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import identity_quotient as common
from project_parent_highest_weight import apply
from sp3_verify import q_literal,raising_literal


def add(*pieces):
    result=Counter()
    for coefficient,row in pieces:
        for word,value in row.items():
            result[word]+=coefficient*value
    return {word:value for word,value in result.items() if value}


def run(inputs,output):
    output.mkdir(parents=True,exist_ok=True)
    first=common.load(inputs/"odd_linear_lower-0-1.pkl.gz")
    second=common.load(inputs/"odd_linear_lower-1-1.pkl.gz")
    second=add((1,second),(-Fraction(1,6),apply(first,1,0)))
    anti_last=common.load(inputs/"odd_annihilate-2-0.pkl.gz")
    anti_first=common.load(inputs/"odd_annihilate-0-0.pkl.gz")
    anti_first=add((1,anti_first),(Fraction(1,7),apply(anti_last,2,0)),
                   (-Fraction(1,7),apply(apply(anti_last,2,1),1,0)))
    conformal=common.load(inputs/"conformal-1-0.pkl.gz")
    rows=[("odd-linear-first",(1,0,8,2,2),first),
          ("odd-linear-second",(1,0,7,3,2),second),
          ("odd-annihilate-last",(1,1,7,2,1),anti_last),
          ("odd-annihilate-first",(1,1,6,2,2),anti_first),
          ("conformal",(1,0,7,2,2),conformal)]
    entries=[]
    for name,weight,row in rows:
        start=time.monotonic_ns()
        assert not apply(row,0,1) and not apply(row,1,2) and not raising_literal(row,3),name
        image=q_literal(row)
        common.dump(output/f"{name}.pkl.gz",row)
        common.dump(output/f"{name}-image.pkl.gz",image)
        item=dict(name=name,weight=weight,source_terms=len(row),image_terms=len(image),
                  all_highest_equations_exact=True,literal_universal_closure=not image,
                  input_or_component_sha256=common.native.sha256(output/f"{name}.pkl.gz"),
                  image_sha256=common.native.sha256(output/f"{name}-image.pkl.gz"),
                  wall_ns=time.monotonic_ns()-start)
        entries.append(item)
        print(json.dumps(item),flush=True)
    record=dict(passed=True,source_length=11,complete_lowering_highest_components=entries,
                component_proof="The six odd linear lowerers transform in the flavour fundamental and the dotted doublet; (7,2,2) tensor (1,0,0) has exactly (8,2,2) and (7,3,2). The three odd annihilators transform in the antifundamental; its two types are (7,2,1) and (6,2,2). The two conformal lowerers form one dotted doublet. The explicit subtraction coefficients are fixed by the raising equations and every resulting highest equation is checked literally.",
                primitive_or_score_claim=False,code_sha256=common.native.sha256(__file__))
    common.native.save_json(output/"result.json",record)
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    run(args.inputs,args.output)
