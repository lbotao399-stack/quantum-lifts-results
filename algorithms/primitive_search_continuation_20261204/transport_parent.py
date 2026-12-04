#!/usr/bin/env python3
"""Execute the registered four odd native actions and their exact return.

The result proves existence and non-exactness of a lower class through its
nonzero return. It does not prove primitivity or exhaust descendants.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import resource
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/sp4_discovery_20261204"))
import super_transport as transport
sys.path.insert(0,str(ROOT/"algorithms/primitive_search_continuation_20261204"))
import identity_quotient as common
from sp3_verify import q_literal,raising_literal,canonical_literal


def run(certificate,output):
    output.mkdir(parents=True,exist_ok=True)
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    packet=common.load(certificate)
    assert packet["result"]["passed"] and packet["result"]["group"]=="Sp(4)"
    assert len(packet["cycles"])==1
    cycle,defect,dual=packet["cycles"][0],packet["defects"][0],packet["trace_duals"][0]
    assert q_literal(cycle)==defect
    assert sum(dual.get(word,0)*value for word,value in defect.items())==1
    sequence=[(1,0),(1,1),(2,0),(2,1)]
    parent=cycle
    stages=[]
    for flavour,direction in sequence:
        parent=transport.apply(parent,flavour,direction)
        record=dict(stage="forward",flavour=flavour,direction=direction,terms=len(parent))
        stages.append(record)
        print(json.dumps(record),flush=True)
    common.dump(output/"parent-polynomial.pkl.gz",parent)
    returned=parent
    for flavour,direction in reversed(sequence):
        returned=transport.apply(returned,flavour,direction,reverse=True)
        record=dict(stage="reverse",flavour=flavour,direction=direction,terms=len(returned))
        stages.append(record)
        print(json.dumps(record),flush=True)
    assert returned=={word:72*value for word,value in cycle.items()}
    # Check the exact native parent charges, signed trace normal form, and
    # all flavour/dotted raising equations of the actual printed polynomial.
    for word in parent:
        assert canonical_literal(word)==(1,word)
        assert sum(map(len,word))==11
        charge=[0]*5
        for trace in word:
            for a,b,theta in trace:
                charge[0]+=a;charge[1]+=b
                for i in theta:charge[i+2]+=1
        assert charge==[1,1,7,2,2]
    raising=[not raising_literal(parent,i) for i in (1,2,3)]
    # The four graded anticommutations give positive total sign.
    transported_defect=defect
    for flavour,direction in sequence:
        transported_defect=transport.apply(transported_defect,flavour,direction)
    literal_defect=q_literal(parent)
    assert literal_defect==transported_defect
    common.dump(output/"parent-defect.pkl.gz",literal_defect)
    result=dict(passed=True,group="Sp(4)=USp(8)",field="Q",length=11,
                original_dotted_first_weight=[3,3,7,0,0],
                parent_dotted_first_weight=[1,1,7,2,2],
                original_physical_charges=dict(E=15,R=[9,2,2],J_L=1,J_R=0,level=32),
                parent_physical_charges=dict(E=13,R=[7,2,2],J_L=1,J_R=0,level=28),
                original_terms=len(cycle),parent_terms=len(parent),parent_defect_terms=len(literal_defect),
                exact_return_coefficient=72,exact_original_dual_pairing="1",
                literal_parent_differential_equals_transported_finite_identity=True,
                highest_weight_raising_results=raising,stages=stages,
                parent_non_exactness="A Q0-exact parent would have a Q0-exact reverse image; the exact reverse image is72times the independently certified nonzero original class.",
                parent_fortuity="All four reverse actions preserve stable trace cochains and graded Q0. A stable lift of the parent would yield a stable lift of the original class, whose complete stable cohomology iszero.",
                complete_parent_cohomology_dimension_claim=False,
                proper_product_and_descendant_quotient_complete=False,
                primitive_family_or_quantum_lift_or_score_claim=False,
                input_certificate_sha256=common.native.sha256(certificate),
                operator_definition_sha256=common.native.sha256(ROOT/"algorithms/sp4_discovery_20261204/super_transport.py"),
                independent_Q0_sha256=common.native.sha256(ROOT/"algorithms/native_solver_20261204/sp3_verify.py"),
                code_sha256=common.native.sha256(__file__),
                wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    common.native.save_json(output/"result.json",result)
    print(json.dumps(result),flush=True)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    run(args.certificate,args.output)
