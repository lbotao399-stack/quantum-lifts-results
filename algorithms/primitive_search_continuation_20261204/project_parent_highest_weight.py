#!/usr/bin/env python3
"""Correct the registered raw parent by an exact flavour projector.

At weight (7,2,2), an E23-highest vector has GL2(23) type(2,2).
Polynomial GL3 branching therefore permits highest types(7,2,2),(8,2,1),
(9,2,0). On this weight A=sum(i<j) Eji Eij has eigenvalues0,8,18.
The projector onto the first type is(144-26A+A^2)/144. We additionally
check every raising equation on the actual output and certify its nonzero
return by the already constructed complete original cohomology dual.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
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
from sp3_verify import canonical_literal,q_literal,raising_literal


def letter_action(letter,i,j):
    a,b,theta=letter
    if j not in theta or i in theta:
        return None
    changed=tuple(sorted(i if value==j else value for value in theta))
    sign=(-1)**(theta.index(j)+sum(value<i for value in theta if value!=j))
    return (a,b,changed),sign


def raw(sequence,i,j):
    answer=Counter()
    for position,letter in enumerate(sequence):
        changed=letter_action(letter,i,j)
        if changed:
            value,sign=changed
            answer[sequence[:position]+(value,)+sequence[position+1:]]+=sign
    return {word:value for word,value in answer.items() if value}


def apply(row,i,j):
    answer=Counter()
    for word,coefficient in row.items():
        for ti,trace in enumerate(word):
            for position,letter in enumerate(trace):
                changed=letter_action(letter,i,j)
                if changed:
                    value,sign=changed
                    target=word[:ti]+(trace[:position]+(value,)+trace[position+1:],)+word[ti+1:]
                    factor,canonical=canonical_literal(target)
                    if factor:
                        answer[canonical]+=coefficient*sign*factor
    return {word:value for word,value in answer.items() if value}


def lowering_raising(row):
    result=Counter()
    for i,j in ((0,1),(0,2),(1,2)):
        raised=apply(row,i,j)
        if raised:
            for word,value in apply(raised,j,i).items():
                result[word]+=value
    return {word:value for word,value in result.items() if value}


def check_commutation():
    checks=0
    for a,b,bits in product(range(2),range(2),product((0,1),repeat=3)):
        theta=tuple(i for i,bit in enumerate(bits) if bit)
        if not a+b+len(theta):
            continue
        source=((a,b,theta),)
        for i,j in product(range(3),repeat=2):
            if i==j:
                continue
            residue=Counter()
            for word,value in raw(source,i,j).items():
                for changed,factor in transport.raw_q(word).items():
                    residue[changed]+=value*factor
            for word,value in transport.raw_q(source).items():
                for changed,factor in raw(word,i,j).items():
                    residue[changed]-=value*factor
            assert not any(residue.values())
            checks+=1
    return checks


def run(parent,certificate,output):
    output.mkdir(parents=True,exist_ok=True)
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    controls=check_commutation()
    source=common.load(parent)
    packet=common.load(certificate)
    assert not apply(source,1,2)
    first=lowering_raising(source)
    print(json.dumps(dict(stage="first_Casimir_action",terms=len(first))),flush=True)
    second=lowering_raising(first)
    print(json.dumps(dict(stage="second_Casimir_action",terms=len(second))),flush=True)
    projected=Counter(source)
    for word,value in first.items():projected[word]-=Fraction(13,72)*value
    for word,value in second.items():projected[word]+=Fraction(1,144)*value
    projected={word:value for word,value in projected.items() if value}
    assert projected and not apply(projected,0,1) and not apply(projected,1,2)
    assert not raising_literal(projected,3)
    common.dump(output/"highest-parent.pkl.gz",projected)
    print(json.dumps(dict(stage="all_highest_weight_equations_exact",terms=len(projected))),flush=True)
    returned=projected
    for flavour,direction in ((2,1),(2,0),(1,1),(1,0)):
        returned=transport.apply(returned,flavour,direction,reverse=True)
        print(json.dumps(dict(stage="reverse_return",flavour=flavour,direction=direction,
                              terms=len(returned))),flush=True)
    image=q_literal(returned)
    dual=packet["trace_duals"][0]
    pairing=sum(dual.get(word,0)*value for word,value in image.items())
    assert pairing
    common.dump(output/"highest-parent-return.pkl.gz",returned)
    common.dump(output/"highest-parent-return-image.pkl.gz",image)
    result=dict(passed=True,group="Sp(4)=USp(8)",field="Q",length=11,
                parent_dotted_first_weight=[1,1,7,2,2],
                physical_charges=dict(E=13,R=[7,2,2],J_L=1,J_R=0,level=28),
                raw_parent_terms=len(source),highest_parent_terms=len(projected),
                exact_projector_coefficients=["1","-13/72","1/144"],
                all_flavour_and_dotted_highest_weight_equations_exact=True,
                independent_native_flavour_Q0_commutator_controls=controls,
                complete_checked_letter_domain="0<=a,b<=1, all subsets of the three flavour indices, zero letter excluded",
                returned_original_class_pairing=str(pairing),return_terms=len(returned),
                return_image_terms=len(image),
                closure_proof="The raw parent defect is an explicitly transported finite trace identity. The even flavour generators preserve that ideal and commute with Q0 on every allowed letter; the exact polynomial projector therefore preserves finite closure.",
                non_exactness_and_fortuity_proof="The four reverse odd actions preserve Q0 and the stable trace subcomplex. Their returned class has the printed nonzero pairing with the complete original cohomology dual, which annihilates all finite identities and boundaries and all stable classes.",
                all_product_descendant_and_old_family_exclusions_complete=False,
                primitive_family_or_quantum_lift_or_score_claim=False,
                input_parent_sha256=common.native.sha256(parent),
                input_certificate_sha256=common.native.sha256(certificate),
                code_sha256=common.native.sha256(__file__),
                wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    common.native.save_json(output/"result.json",result)
    print(json.dumps(result),flush=True)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent",type=Path,required=True)
    parser.add_argument("--certificate",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    run(args.parent,args.certificate,args.output)
