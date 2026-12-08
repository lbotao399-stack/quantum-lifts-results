"""Exact caching of the independent native tuple arithmetic.

No packed production canonicalizer, projector, or differential is imported.
Canonicalizing individual traces and then sorting graded trace factors is the
literal canonicalizer's factorization, with no change to its normal form.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'algorithms/sp4_incoming_20261204'))
import verify_augmented_rank as independent
base=independent.base
from project_parent_highest_weight import letter_action
from sp3_verify import canonical_literal as original_canonical
P=base.P

@lru_cache(maxsize=80000)
def one_trace(trace):
    coefficient,word=original_canonical((trace,))
    if not coefficient:return 0,()
    assert len(word)==1
    return coefficient,word[0]

@lru_cache(maxsize=100000)
def canonical(word):
    factor=1;traces=[];odd_traces=[]
    for trace in word:
        sign,ordered=one_trace(trace)
        if not sign:return 0,()
        factor*=sign;traces.append(ordered)
        if sum((len(letter[2])+1)%2 for letter in ordered)%2:
            if ordered in odd_traces:return 0,()
            factor*=(-1)**sum(previous>ordered for previous in odd_traces)
            odd_traces.append(ordered)
    return factor,tuple(sorted(traces))

@lru_cache(maxsize=80000)
def flavour_word(word,i,j):
    result=Counter()
    for ti,trace in enumerate(word):
        for pos,letter in enumerate(trace):
            changed=letter_action(letter,i,j)
            if changed is None:continue
            target,sign=changed
            monomial=word[:ti]+(trace[:pos]+(target,)+trace[pos+1:],)+word[ti+1:]
            multiplier,ordered=canonical(monomial)
            if multiplier:result[ordered]+=sign*multiplier
    return tuple((w,c) for w,c in result.items() if c)

def flavour(row,i,j):
    result=Counter()
    for word,coefficient in row.items():
        for target,factor in flavour_word(word,i,j):result[target]+=factor*coefficient
    return {word:coefficient for word,coefficient in result.items() if coefficient}

def project(row):
    for first,second,shift in ((1,2,2),(0,2,3),(0,1,2)):
        accumulator=Counter(row);numerator=denominator=1;raised=row
        for order in range(1,15):
            raised=base.reduce(flavour(raised,first,second))
            if not raised:break
            numerator=-numerator
            denominator*=order*(base.native_input.WEIGHT[first+2]-base.native_input.WEIGHT[second+2]+shift+order-1)
            lowered=raised
            for _ in range(order):lowered=base.reduce(flavour(lowered,second,first))
            coefficient=numerator*pow(denominator,-1,P)%P
            for word,value in lowered.items():accumulator[word]+=coefficient*value
        else:raise AssertionError('Highest projection exceeded the exact total-degree bound')
        row=base.reduce(accumulator)
    assert not base.reduce(flavour(row,0,1)) and not base.reduce(flavour(row,1,2))
    return row

@lru_cache(maxsize=80000)
def q_word(word):
    result=Counter();preceding=0
    for ti,trace in enumerate(word):
        for pos,(a,b,theta) in enumerate(trace):
            assert a==b==0
            for count in range(1,len(theta)):
                for first in combinations(theta,count):
                    second=tuple(i for i in theta if i not in first)
                    exponent=preceding+len(theta)+(len(first)+1)*len(second)+sum(i>j for i in first for j in second)
                    changed=word[:ti]+(trace[:pos]+((0,0,first),(0,0,second))+trace[pos+1:],)+word[ti+1:]
                    sign,ordered=canonical(changed)
                    if sign:result[ordered]+=(-1)**exponent*sign
            preceding+=(len(theta)+1)%2
    return tuple((word,coefficient) for word,coefficient in result.items() if coefficient)

def q(row):
    result=Counter()
    for word,coefficient in row.items():
        for target,factor in q_word(word):result[target]+=factor*coefficient
    return base.reduce(result)

def cache_counts():
    return {name:getattr(sys.modules[__name__],name).cache_info()._asdict() for name in ('one_trace','canonical','flavour_word','q_word')}
