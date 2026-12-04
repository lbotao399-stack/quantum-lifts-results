#!/usr/bin/env python3
"""Saturate the complete identity-boundary image by an exact dimension bound.

The preceding complete identity bank supplies independent closed middle
identities. Rank-nullity then bounds Q0(I_middle). Independent Pfaffian
images reaching that bound span the entire image, including unprinted
middle identities. A failure to attain the bound remains incomplete.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import sys
import time

from flint import nmod_mat

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/symplectic_relations_20261204"))
from generate import RowSpace,native
from pfaffian import patterns,relation,singlet,dotted


def run(previous,output,limit):
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    bank=json.loads(gzip.decompress(previous.read_bytes()))
    assert bank["passed"]
    rank,weight,length=bank["rank"],tuple(bank["weight"]),bank["length"]+1
    preceding=[{native.decoded(word):int(value) for value,word in row} for row in bank["relations"]]
    closed=[native.q(row) for row in preceding]
    assert all(not native.q(row) for row in closed)
    minor,matrix,words=native.formal_rank(closed,1000003)
    # A nonzero full-row minor gives the exact preceding identity-map rank.
    assert minor["rank"]==len(preceding)
    formal=sum(native.dimensions(weight,length,length).values())
    finite=sum(native.dimensions(weight,length,rank).values())
    upper=formal-finite-minor["rank"]
    assert upper>=0
    contents=native.contents(weight,length)
    allowed=patterns(rank,length)
    rng=random.Random(20261204000+100*rank+length)
    basis,recipes,polynomials,images=RowSpace(),[],[],[]
    attempts,zero,dependent=0,0,0
    while len(images)<upper and attempts<limit:
        content=contents[attempts%len(contents)]
        letters=list(content)
        rng.shuffle(letters)
        pattern=(attempts//len(contents))%len(allowed)
        attempts+=1
        row=singlet(relation(tuple(letters),rank,pattern,native.canonical),weight[0],native.canonical)
        image=native.q(row)
        if not image:
            zero+=1
            continue
        assert not dotted(row,True,native.canonical)
        assert not native.q(image)
        if not basis.add(image):
            dependent+=1
            continue
        recipes.append(dict(letters=[[a,b,list(theta)] for a,b,theta in letters],pattern=pattern))
        polynomials.append(row)
        images.append(image)
        if len(images)%10==0 or len(images)==upper:
            print(json.dumps(dict(stage="complete_image_lower_bound",rank=len(images),
                                  upper=upper,attempts=attempts,elapsed_ns=time.monotonic_ns()-start)),flush=True)
    selected=nmod_mat([[row.get(word,0) for word in basis.pivots] for row in images],1000003)
    determinant=int(selected.det()) if images else 1
    assert determinant
    record=dict(schema="complete-symplectic-identity-boundary-image-v1",passed=len(images)==upper,
                rank=rank,weight=weight,length=length,formal_dimension=formal,native_dimension=finite,
                complete_identity_dimension=formal-finite,
                independent_closed_identity_dimension=minor["rank"],
                complete_identity_image_rank_upper_bound=upper,
                generated_identity_image_rank=len(images),
                previous_identity_bank_sha256=native.sha256(previous),
                previous_map_minor=minor,recipes=recipes,relations=native.export_rows(polynomials),
                images=native.export_rows(images),
                minor=dict(prime=1000003,determinant=determinant,
                           coordinate_words=[native.encoded(word) for word in basis.pivots]),
                attempts=attempts,zero_attempts=zero,dependent_attempts=dependent,
                proof="The preceding complete identity bank has an injective Q0 map, whose image lies in the middle-identity kernel by literal nilpotence. Subtracting its rank from the complete character identity dimension bounds the middle identity-map rank. The printed nonzero image minor saturates that upper bound.",
                all_unprinted_middle_identity_images_retained_by_exact_rank_bound=True,
                wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in [Path(__file__),ROOT/"algorithms/symplectic_relations_20261204/pfaffian.py"]})
    native.save_json(output,record)
    print(json.dumps({key:record[key] for key in ["passed","complete_identity_dimension","independent_closed_identity_dimension","generated_identity_image_rank","attempts","wall_ns","cpu_ns"]}),flush=True)
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--limit",type=int,default=20000)
    args=parser.parse_args()
    if not run(args.previous,args.output,args.limit)["passed"]:
        raise SystemExit(2)
