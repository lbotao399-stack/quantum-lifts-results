#!/usr/bin/env python3
"""Exclude finite fortuity in all possible length-nine proper-product factors.

The registered one-flavour length-eleven target has total coordinate degree13.
Every invariant factor has length>=2. Only a length-nine factor can first see
Sp4 trace identities, in its length-ten differential image. A degree-nine
length-nine factor uses only first Taylor letters and is universally closed.
For every remaining factor its complementary length-two factor therefore has
coordinate degree2 or3. SU2 dotted-spin coupling to the target singlet gives
the complete eight-channel overcover below.
No candidate factor or factor cohomology class is supplied.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpz_mat

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import q_literal

CHANNELS=[(3,3,5,0,0),(3,2,6,0,0),(2,2,7,0,0),
          (3,2,5,0,0),(3,1,6,0,0),(2,2,6,0,0),
          (3,0,7,0,0),(2,1,7,0,0)]


def run(output,indices):
    output.mkdir(parents=True,exist_ok=True)
    library=native.library(output,8,1000003)
    for index in indices:
        weight=CHANNELS[index]
        target=output/f"channel-{index}.json"
        if target.exists():
            assert json.loads(target.read_text())["passed"]
            continue
        start,cpu=time.monotonic_ns(),time.process_time_ns()
        groups,construction=native.highest_weights(weight,9)
        assert len(groups)==1
        degree,rows=next(iter(groups.items()))
        character=native.dimensions(weight,9,4)
        assert character=={degree:len(rows)},"Finite source identities require the full quotient solver."
        images=[native.q(row) for row in rows]
        for row,image in zip(rows,images):
            assert q_literal(row)==image and not q_literal(image)
        minor,matrix,words=native.formal_rank(images,1000003)
        exact=int(fmpz_mat(matrix.toarray().tolist()).rank())
        assert exact==minor["rank"]
        print(json.dumps(dict(stage="complete_formal_factor_map",index=index,weight=weight,
                              source_dimension=len(rows),exact_formal_rank=exact)),flush=True)
        selected=[images[i] for i in minor["rows"]]
        alphabet=sorted({letter for row in selected for word in row for trace in word for letter in trace})
        # This frame certifies independence of the ENTIRE formal image only;
        # it is not presented as a complete target-cochain evaluation frame.
        if exact:
            values,frame=native.character_frame(selected,exact,degree+1,alphabet,4,1000003,library,
                                                 202612049001+104729*index)
        else:
            frame=dict(dimension=0,determinant=1,prime=1000003,minor_rows=[],samples=[],alphabet=[])
        result=dict(passed=True,index=index,group="Sp(4)",weight=list(weight),source_length=9,
                    complete_source_dimension=len(rows),finite_source_identity_dimension=0,
                    formal_Q0_rank_over_Q=exact,finite_Q0_rank_over_Q=exact,
                    complete_fortuitous_quotient_dimension=0,
                    stable_cohomology_dimension_not_needed=True,
                    full_source_generation=construction,formal_image_minor=minor,
                    finite_image_frame=frame,all_images_Q0_checked_independently=True,
                    proof="The source has identical finite and universal dimensions. Exact formal rank plus an equally large nonzero finite-colour image minor proves equality of their kernels, so every finite closed source has a universal closed lift.",
                    literal_source_inputs=native.source_inputs(),
                    code_sha256=native.sha256(__file__),
                    wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                    max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        native.save_json(target,result)
        print(json.dumps({key:value for key,value in result.items()
                          if key not in ("literal_source_inputs","formal_image_minor","finite_image_frame")}),flush=True)
    complete=all((output/f"channel-{i}.json").exists() for i in range(len(CHANNELS)))
    if complete:
        receipt=dict(passed=True,scope="Complete eight-channel length-nine factor overcover only",
                     factor_channels=[dict(weight=list(CHANNELS[i]),
                                           certificate_sha256=native.sha256(output/f"channel-{i}.json"))
                                      for i in range(len(CHANNELS))],
                     all_factor_fortuitous_quotients_zero=True,
                     lower_length_identity_exclusion_requires_symplectic_second_fundamental_theorem=True,
                     full_descendant_or_old_family_exclusion=False,
                     primitive_family_or_score_claim=False)
        native.save_json(output/"complete-factor-overcover.json",receipt)
        print(json.dumps(receipt),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--indices",type=int,nargs="+",default=list(range(8)))
    args=parser.parse_args()
    assert set(args.indices).issubset(range(8))
    run(args.output,args.indices)
