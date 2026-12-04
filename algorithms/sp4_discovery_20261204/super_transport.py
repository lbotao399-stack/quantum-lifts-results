#!/usr/bin/env python3
"""Literal suspended odd coordinate actions in the unchanged native Taylor basis.

The initial unsuspended registration is retained as a rejected control.
Native letters are the parity shift of the coordinate monomials; the extra
(-1)^len(theta) below is forced by graded commutation with the native Q0.
No parent class is constructed by the control-only entry point.
"""
from __future__ import annotations

from collections import Counter
from itertools import combinations, product
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal


def parity(letter):
    return (len(letter[2])+1)%2


def letter_action(letter, flavour, direction, reverse=False, suspended=True):
    a,b,theta = letter
    suspension = len(theta) if suspended else 0
    if reverse:
        if flavour not in theta:
            return None
        changed = (a+(direction==0),b+(direction==1),tuple(i for i in theta if i!=flavour))
        factor = (a+1 if direction==0 else b+1)*(-1)**(suspension+theta.index(flavour))
    else:
        if not (a,b)[direction] or flavour in theta:
            return None
        changed = (a-(direction==0),b-(direction==1),tuple(sorted(theta+(flavour,))))
        factor = (-1)**(suspension+sum(i<flavour for i in theta))
    return changed,factor


def raw_action(sequence, flavour, direction, reverse=False, suspended=True):
    result,preceding = Counter(),0
    for index,letter in enumerate(sequence):
        action = letter_action(letter,flavour,direction,reverse,suspended)
        if action is not None:
            changed,factor = action
            result[sequence[:index]+(changed,)+sequence[index+1:]] += (-1)**preceding*factor
        preceding += parity(letter)
    return {word:coefficient for word,coefficient in result.items() if coefficient}


def raw_q(sequence):
    """Independent literal native Taylor splitter, before taking traces."""
    result,preceding = Counter(),0
    for index,(a,b,theta) in enumerate(sequence):
        for left_a in range(a+1):
            for left_b in range(b+1):
                for count in range(len(theta)+1):
                    for left_theta in combinations(theta,count):
                        right_theta = tuple(i for i in theta if i not in left_theta)
                        left = left_a,left_b,left_theta
                        right = a-left_a,b-left_b,right_theta
                        if not sum(left[:2])+len(left[2]) or not sum(right[:2])+len(right[2]):
                            continue
                        exponent = preceding+len(theta)+(len(left_theta)+1)*len(right_theta)
                        exponent += sum(i>j for i in left_theta for j in right_theta)
                        result[sequence[:index]+(left,right)+sequence[index+1:]] += (-1)**exponent
        preceding += parity((a,b,theta))
    return {word:coefficient for word,coefficient in result.items() if coefficient}


def anticommutator(sequence, flavour, direction, reverse=False, suspended=True):
    result = Counter()
    for word,coefficient in raw_action(sequence,flavour,direction,reverse,suspended).items():
        for changed,factor in raw_q(word).items():
            result[changed] += coefficient*factor
    for word,coefficient in raw_q(sequence).items():
        for changed,factor in raw_action(word,flavour,direction,reverse,suspended).items():
            result[changed] += coefficient*factor
    return {word:coefficient for word,coefficient in result.items() if coefficient}


def apply(row, flavour, direction, reverse=False):
    """Odd derivation on every native trace and multitrace, with literal signs."""
    result = Counter()
    for word,coefficient in row.items():
        preceding = 0
        for trace_index,trace in enumerate(word):
            for position,letter in enumerate(trace):
                action = letter_action(letter,flavour,direction,reverse,True)
                if action is not None:
                    changed,factor = action
                    new_trace = trace[:position]+(changed,)+trace[position+1:]
                    new_word = word[:trace_index]+(new_trace,)+word[trace_index+1:]
                    sign,canonical = canonical_literal(new_word)
                    if sign:
                        result[canonical] += coefficient*(-1)**preceding*factor*sign
                preceding += parity(letter)
    return {word:coefficient for word,coefficient in result.items() if coefficient}


def check_operators(path):
    failed_input = ((0,1,(2,)),)
    failed = anticommutator(failed_input,1,1,suspended=False)
    expected = {((0,0,(1,)),(0,0,(2,))):2,((0,0,(2,)),(0,0,(1,))):-2}
    assert failed == expected
    checks = []
    for a,b,bits in product(range(4),range(4),product((0,1),repeat=3)):
        theta = tuple(i for i,present in enumerate(bits) if present)
        if not a+b+len(theta):
            continue
        for flavour,direction,reverse in product((1,2),(0,1),(False,True)):
            assert not anticommutator(((a,b,theta),),flavour,direction,reverse,suspended=True)
            checks.append([a,b,list(theta),flavour,direction,reverse])
    record = {"passed":True,"scope":"native odd operator convention checks only; no parent representative used",
        "prior_unsuspended_control":{"rejected":True,"input":[[0,1,[2]]],"flavour_zero_based":1,
            "direction":"minus","nonzero_free_tensor_residual":[[coefficient,[[a,b,list(theta)] for a,b,theta in word]] for word,coefficient in sorted(failed.items())]},
        "suspension_sign":"(-1)^len(theta)","all_eight_odd_operators_checked":True,
        "complete_letter_domain":{"a":[0,1,2,3],"b":[0,1,2,3],"theta":"all subsets of {0,1,2}","zero_letter_excluded":True},
        "graded_commutator_checks":len(checks),"checks":checks,
        "proof_extension":"The graded anticommutator of two odd derivations is an even derivation. Its vanishing on every admissible letter implies vanishing on every product and trace in the registered sectors. All letters in those sectors and their Q0 splittings lie in the checked domain.",
        "code_sha256":native.sha256(Path(__file__))}
    native.save_json(path,record)
    print(json.dumps({"passed":True,"checks":len(checks),"prior_unsuspended_control_rejected":True,"output":str(path)}))
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--operator-controls",type=Path,required=True)
    args = parser.parse_args()
    check_operators(args.operator_controls)
