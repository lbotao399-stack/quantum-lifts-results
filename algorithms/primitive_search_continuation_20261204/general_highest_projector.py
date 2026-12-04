#!/usr/bin/env python3
"""Exact rational compact highest projector in unchanged native conventions.

Every returned polynomial is checked against all three raising operators.
For identity generation only its being a nonzero highest finite identity is
used; completeness is established separately by independent dimensions.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
from project_parent_highest_weight import apply
sys.path.insert(0,str(ROOT/"algorithms/symplectic_relations_20261204"))
from pfaffian import dotted
from sp3_verify import canonical_literal


def root_project(row,raise_action,lower_action,weight,shift):
    result=Counter(row)
    raised=row
    coefficient=Fraction(1)
    k=0
    while raised:
        k+=1
        raised=raise_action(raised)
        if not raised:
            break
        coefficient=-coefficient/Fraction(k*(weight+shift+k-1))
        lowered=raised
        for _ in range(k):
            lowered=lower_action(lowered)
        for word,value in lowered.items():
            result[word]+=coefficient*value
    return {word:value for word,value in result.items() if value}


def highest(row,weight):
    a,b,u,v,w=weight
    assert a>=b and u>=v>=w
    if b:
        row=root_project(row,lambda r:dotted(r,True,canonical_literal),
                         lambda r:dotted(r,False,canonical_literal),a-b,2)
    for i,j,shift in ((1,2,2),(0,2,3),(0,1,2)):
        if row:
            row=root_project(row,lambda r:apply(r,i,j),lambda r:apply(r,j,i),
                             weight[2+i]-weight[2+j],shift)
    assert not apply(row,0,1) and not apply(row,1,2)
    assert not dotted(row,True,canonical_literal)
    if row:
        denominator=math.lcm(*(Fraction(value).denominator for value in row.values()))
        integer={word:int(value*denominator) for word,value in row.items()}
        divisor=math.gcd(*integer.values())
        if integer[min(integer)]<0:
            divisor=-divisor
        return {word:value//divisor for word,value in integer.items()}
    return {}
