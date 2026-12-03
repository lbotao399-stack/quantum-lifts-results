"""Exact Q0 derivation with its matrix commutators kept as single factors.

Codes 7,8,9,10 are temporary evaluator slots containing the existing Q0 images
of psi1,psi2,psi3,f. They introduce no physical letters or new normalization.
"""
from collections import defaultdict
from functools import lru_cache
import numpy as np


def odd(letter):
    return 3<=letter<=5 or letter==10


def add_derived_letters(frame):
    from fortuity.bmn.words import QLET
    assert set(frame.L)==set(range(7))
    for original in (3,4,5,6):
        degree=1-int(odd(original))
        value=np.zeros((frame.P,frame.k if degree else 1,7,7),dtype=np.int64)
        for coefficient,(left,right) in QLET[original]:
            assert frame.L[left][0]+frame.L[right][0]==degree
            value=(value+coefficient*(np.matmul(frame.L[left][1],frame.L[right][1])%frame.p))%frame.p
        frame.L[original+4]=(degree,np.ascontiguousarray(value))


@lru_cache(maxsize=32768)
def canonical_trace(word):
    if len(word)<2:
        return 0,None
    fermions=sum(map(odd,word))
    seen={}
    for orientation,start_sign in ((word,1),(word[::-1],(-1)**(len(word)+fermions*(fermions-1)//2))):
        rotated,sign=orientation,start_sign
        for _ in range(len(word)):
            if rotated in seen and seen[rotated]!=sign:
                return 0,None
            seen[rotated]=sign
            if odd(rotated[0]) and (fermions-1)%2:
                sign=-sign
            rotated=rotated[1:]+rotated[:1]
    result=min(seen)
    return seen[result],result


def canonical_multi(traces):
    signs=1
    canon=[]
    for trace in traces:
        sign,word=canonical_trace(trace)
        if not sign:
            return 0,None
        signs*=sign
        canon.append(word)
    odd_words=[word for word in canon if sum(map(odd,word))%2]
    if len(set(odd_words))!=len(odd_words):
        return 0,None
    inversions=sum(left>right for index,left in enumerate(odd_words) for right in odd_words[index+1:])
    return signs*(-1 if inversions%2 else 1),((),tuple(sorted(canon)))


def action(expression,prime):
    result=defaultdict(int)
    for (paths,traces),coefficient in expression.items():
        assert not paths
        sign=1
        for trace_index,trace in enumerate(traces):
            for letter_index,letter in enumerate(trace):
                if 3<=letter<=6:
                    changed=trace[:letter_index]+(letter+4,)+trace[letter_index+1:]
                    normalization,word=canonical_multi(traces[:trace_index]+(changed,)+traces[trace_index+1:])
                    if normalization:
                        result[word]+=sign*normalization*coefficient
                if odd(letter):
                    sign=-sign
    return {word:int(coefficient)%prime for word,coefficient in result.items() if coefficient%prime}


def degree(word):
    return sum(odd(letter) for trace in word[1] for letter in trace)
