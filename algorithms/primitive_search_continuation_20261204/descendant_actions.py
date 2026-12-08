#!/usr/bin/env python3
"""Exact native residual-superconformal controls and parent lowering images.

The existing positive one-letter radial norm is (a+b+|theta|-1)!/(a!b!).
No representative is rescaled. All controls are in the free tensor algebra;
the two creation operators commute with Q0 up to a displayed gauge action.
This diagnostic alone does not decide any nonzero lowering image in cohomology.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import identity_quotient as common
sys.path.insert(0,str(ROOT/"algorithms/sp4_discovery_20261204"))
import super_transport as transport
from sp3_verify import canonical_literal


def norm(letter):
    a,b,theta=letter
    return Fraction(math.factorial(a+b+len(theta)-1),math.factorial(a)*math.factorial(b))


def action(letter,kind,index,direction=0):
    a,b,theta=letter
    degree=a+b+len(theta)
    if kind in ("odd_linear_lower","odd_linear_raise"):
        return transport.letter_action(letter,index,direction,kind.endswith("raise"))
    if kind=="translation":
        return (a+(index==0),b+(index==1),theta),(a+1 if index==0 else b+1)
    if kind=="conformal":
        if not (a,b)[index] or degree==1:
            return None
        return (a-(index==0),b-(index==1),theta),degree-1
    if kind=="odd_create":
        if index in theta:
            return None
        return (a,b,tuple(sorted(theta+(index,)))),(-1)**(len(theta)+sum(i<index for i in theta))
    if kind=="odd_annihilate":
        if index not in theta or degree==1:
            return None
        return (a,b,tuple(i for i in theta if i!=index)),(degree-1)*(-1)**(len(theta)+theta.index(index))
    raise ValueError(kind)


def raw(sequence,kind,index,direction=0):
    odd=kind.startswith("odd")
    answer=Counter()
    preceding=0
    for position,letter in enumerate(sequence):
        target=action(letter,kind,index,direction)
        if target:
            changed,coefficient=target
            answer[sequence[:position]+(changed,)+sequence[position+1:]]+=coefficient*(-1)**(odd*preceding)
        preceding+=transport.parity(letter)
    return {word:value for word,value in answer.items() if value}


def apply(row,kind,index,direction=0):
    odd=kind.startswith("odd")
    answer=Counter()
    for word,value in row.items():
        preceding=0
        for ti,trace in enumerate(word):
            for position,letter in enumerate(trace):
                target=action(letter,kind,index,direction)
                if target:
                    changed,coefficient=target
                    new=word[:ti]+(trace[:position]+(changed,)+trace[position+1:],)+word[ti+1:]
                    sign,canonical=canonical_literal(new)
                    if sign:
                        answer[canonical]+=value*coefficient*sign*(-1)**(odd*preceding)
                preceding+=transport.parity(letter)
    return {word:value for word,value in answer.items() if value}


def commutator(letter,kind,index,direction=0):
    answer=Counter()
    for word,value in raw((letter,),kind,index,direction).items():
        for changed,coefficient in transport.raw_q(word).items():
            answer[changed]+=value*coefficient
    for word,value in transport.raw_q((letter,)).items():
        for changed,coefficient in raw(word,kind,index,direction).items():
            answer[changed]+=(-1 if not kind.startswith("odd") else 1)*value*coefficient
    return {word:value for word,value in answer.items() if value}


def controls():
    kinds=[(kind,index,0) for kind in ("translation","conformal") for index in range(2)]
    kinds += [(kind,index,0) for kind in ("odd_create","odd_annihilate") for index in range(3)]
    kinds += [(kind,index,direction) for kind in ("odd_linear_lower","odd_linear_raise")
              for index,direction in product(range(3),range(2))]
    count,adjoints=0,0
    for a,b,bits in product(range(3),range(3),product((0,1),repeat=3)):
        theta=tuple(i for i,present in enumerate(bits) if present)
        if not a+b+len(theta):
            continue
        letter=(a,b,theta)
        for kind,index,direction in kinds:
            residual=commutator(letter,kind,index,direction)
            if kind in ("translation","odd_create"):
                if kind=="translation":
                    gauge=(int(index==0),int(index==1),())
                    sign=1
                else:
                    gauge=(0,0,(index,))
                    sign=-1
                expected=Counter()
                expected[(gauge,letter)]+=sign
                expected[(letter,gauge)]-=sign*(-1)**(transport.parity(gauge)*transport.parity(letter))
                expected={word:value for word,value in expected.items() if value}
                assert residual==expected,(letter,kind,index,residual,expected)
            else:
                assert not residual,(letter,kind,index,direction,residual)
            count+=1
        for lower,upper,index,direction,sign in [
            ("conformal","translation",i,0,1) for i in range(2)]+[
            ("odd_annihilate","odd_create",i,0,-1) for i in range(3)]+[
            ("odd_linear_lower","odd_linear_raise",i,d,-1) for i,d in product(range(3),range(2))]:
            target=action(letter,lower,index,direction)
            if target:
                changed,value=target
                returned=action(changed,upper,index,direction)
                assert returned and returned[0]==letter
                assert value*norm(changed)==sign*returned[1]*norm(letter)
                adjoints+=1
    return dict(passed=True,commutator_controls=count,adjoint_controls=adjoints,
                letter_domain="0<=a,b<=2 and all theta subsets, except the zero letter",
                creation_commutators="[Q0,P_alpha]=ad(lambda_alpha); {Q0,R_i}=-ad(phi_i)",
                other_graded_Q0_commutators_zero=True,
                adjoints="K_alpha^dagger=P_alpha; S_i^dagger=-R_i; (theta_i partial_z_alpha)^dagger=-z_alpha partial_theta_i",
                meaning="The displayed inner gauge derivations vanish on every invariant trace polynomial. Positivity is the existing compact-colour Wick form; these identities alone do not prove a primary or any cohomological lowering zero.")


def run(parent,output):
    output.mkdir(parents=True,exist_ok=True)
    report=controls()
    common.native.save_json(output/"module-controls.json",report)
    source=common.load(parent)
    lowering=[("conformal",i,0) for i in range(2)]+[("odd_annihilate",i,0) for i in range(3)]
    lowering += [("odd_linear_lower",i,d) for i,d in product(range(3),range(2))]
    entries=[]
    for kind,index,direction in lowering:
        start=time.monotonic_ns()
        row=apply(source,kind,index,direction)
        name=f"{kind}-{index}-{direction}.pkl.gz"
        common.dump(output/name,row)
        item=dict(kind=kind,index=index,direction=direction,terms=len(row),
                  literal_zero=not row,file=name,sha256=common.native.sha256(output/name),
                  wall_ns=time.monotonic_ns()-start)
        entries.append(item)
        print(json.dumps(item),flush=True)
    result=dict(passed=True,scope="Complete eleven native lowering actions on the projected parent",
                input_sha256=common.native.sha256(parent),code_sha256=common.native.sha256(__file__),
                module_controls=report,images=entries,
                nonzero_images_decided_in_finite_cohomology=False,primitive_or_score_claim=False)
    common.native.save_json(output/"result.json",result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parent",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    run(args.parent,args.output)
