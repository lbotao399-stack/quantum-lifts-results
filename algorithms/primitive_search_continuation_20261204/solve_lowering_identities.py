#!/usr/bin/env python3
"""Produce exact finite-identity preimages for parent lowering defects.

A successful output is an explicit existence certificate: every summand is a
projected Pfaffian identity and Q0 eta equals the complete lowering defect.
No sampled span is called complete. An unsuccessful search remains unresolved.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import random
import resource
import sys
import time

from flint import fmpq,fmpq_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import identity_quotient as common
from general_highest_projector import highest
from sp3_verify import canonical_literal,q_literal
sys.path.insert(0,str(ROOT/"algorithms/symplectic_relations_20261204"))
from pfaffian import relation
from generate import RowSpace

CASES=[("conformal",(1,0,7,2,2)),("odd-annihilate-last",(1,1,7,2,1)),
       ("odd-annihilate-first",(1,1,6,2,2)),("odd-linear-first",(1,0,8,2,2))]


def reduced(row,space):
    prime=space.prime
    row={word:int(value)%prime for word,value in row.items() if value%prime}
    while row:
        pivot=min(row)
        if pivot not in space.basis:
            return row
        coefficient=row[pivot]
        for word,value in space.basis[pivot].items():
            changed=(row.get(word,0)-coefficient*value)%prime
            if changed:row[word]=changed
            else:row.pop(word,None)
    return {}


def rational(value):
    return fmpq(str(value))


def solve_exact(images,target,pivots):
    matrix=fmpq_mat([[rational(row.get(word,0)) for row in images] for word in pivots])
    rhs=fmpq_mat([[rational(target.get(word,0))] for word in pivots])
    solution=matrix.solve(rhs)
    coefficients=[Fraction(str(solution[i,0])) for i in range(len(images))]
    residual=Counter(target)
    for coefficient,row in zip(coefficients,images):
        if coefficient:
            for word,value in row.items():residual[word]-=coefficient*value
    assert not any(residual.values()),"Modular span membership did not reconstruct exactly."
    return coefficients


def run(index,components,output,limit):
    name,weight=CASES[index]
    directory=output/name
    directory.mkdir(parents=True,exist_ok=True)
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    target=common.load(components/f"{name}-image.pkl.gz")
    # A common scalar makes modular reduction legitimate without altering the
    # original row: it is restored in the exact rational solve and certificate.
    denominator=1
    import math
    for value in target.values():denominator=math.lcm(denominator,Fraction(value).denominator)
    target_integer={word:int(value*denominator) for word,value in target.items()}
    contents=common.native.contents(weight,11)
    rng=random.Random(202612041109+index*104729)
    space=RowSpace()
    identities,images,recipes=[],[],[]
    attempts,zero,dependent=0,0,0
    result=None
    while attempts<limit:
        letters=list(contents[attempts%len(contents)])
        rng.shuffle(letters)
        attempts+=1
        raw=relation(tuple(letters),4,0,canonical_literal)
        if not raw:
            zero+=1
            continue
        row=highest(raw,weight)
        if not row:
            zero+=1
            continue
        image=q_literal(row)
        if not image or not space.add(image):
            dependent+=1
            continue
        identities.append(row)
        images.append(image)
        recipes.append(dict(letters=[[a,b,list(theta)] for a,b,theta in letters],pattern=0))
        print(json.dumps(dict(name=name,rank=len(images),attempts=attempts,
                              latest_identity_terms=len(row),latest_image_terms=len(image),
                              wall_ns=time.monotonic_ns()-start)),flush=True)
        if reduced(target_integer,space):
            continue
        coefficients=solve_exact(images,target,space.pivots)
        identity=Counter()
        for coefficient,row in zip(coefficients,identities):
            if coefficient:
                for word,value in row.items():identity[word]+=coefficient*value
        identity={word:value for word,value in identity.items() if value}
        assert q_literal(identity)==target
        lowered=common.load(components/f"{name}.pkl.gz")
        universal=Counter(lowered)
        for word,value in identity.items():universal[word]-=value
        universal={word:value for word,value in universal.items() if value}
        assert not q_literal(universal)
        common.dump(directory/"identity-preimage.pkl.gz",identity)
        common.dump(directory/"universal-closed-representative.pkl.gz",universal)
        result=dict(passed=True,name=name,weight=weight,length=11,
                    all_lowering_defect_terms_matched_exactly=True,
                    existence_certificate_only=True,no_full_sampled_span_claim=True,
                    original_lowering_terms=len(lowered),defect_terms=len(target),
                    finite_identity_preimage_terms=len(identity),
                    universally_closed_representative_terms=len(universal),
                    pfaffian_recipes=recipes,identity_combination_coefficients=[str(c) for c in coefficients],
                    exact_equation="Q0(lowered parent - eta) = 0, with eta a rational linear combination of projected rank-eight symplectic Pfaffian identities",
                    source_component_sha256=common.native.sha256(components/f"{name}.pkl.gz"),
                    defect_sha256=common.native.sha256(components/f"{name}-image.pkl.gz"),
                    identity_preimage_sha256=common.native.sha256(directory/"identity-preimage.pkl.gz"),
                    universal_representative_sha256=common.native.sha256(directory/"universal-closed-representative.pkl.gz"))
        break
    if result is None:
        result=dict(passed=False,name=name,weight=weight,length=11,unresolved=True,
                    sampled_Q_identity_rank=len(images),no_nonzero_cohomology_claim=True,
                    pfaffian_recipes=recipes)
    result.update(attempts=attempts,zero_attempts=zero,dependent_attempts=dependent,
                  selected_identity_count=len(images),wall_ns=time.monotonic_ns()-start,
                  cpu_ns=time.process_time_ns()-cpu,max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  source_sha256={p.name:common.native.sha256(p) for p in (Path(__file__),HERE/"general_highest_projector.py")})
    common.native.save_json(directory/"result.json",result)
    common.native.save_json(directory/"projected-pfaffian-identities.json.gz",dict(
        recipes=recipes,weight=weight,length=11,identities=common.native.export_rows(identities),
        images=common.native.export_rows(images)))
    print(json.dumps({key:value for key,value in result.items()
                      if key not in ("pfaffian_recipes","identity_combination_coefficients")}),flush=True)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index",type=int,choices=range(4),required=True)
    parser.add_argument("--components",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--limit",type=int,default=20000)
    args=parser.parse_args()
    result=run(args.index,args.components,args.output,args.limit)
    if not result["passed"]:raise SystemExit(2)
