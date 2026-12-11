"""The complete native pure-dotted trace algebra in divided-jet conventions.

This module implements only literal cyclic/Koszul canonicalization, the
native differential, conjugation, and exact Cartan polynomial evaluation.
No symmetry-selection operator is constructed or applied.
"""
from collections import defaultdict
from functools import lru_cache


@lru_cache(maxsize=32768)
def canonical_multi(traces):
    normalized=[]
    phase=1
    for trace in traces:
        if len(trace)<2:return 0,None
        if any(theta or a<0 or b<0 or a+b==0 for a,b,theta in trace):
            raise ValueError("A native pure-dotted letter is outside its complete relative domain")
        chosen=min(trace[j:]+trace[:j] for j in range(len(trace)))
        signs={(-1)**(j*(len(trace)-1)) for j in range(len(trace)) if trace[j:]+trace[:j]==chosen}
        if len(signs)!=1:return 0,None
        phase*=next(iter(signs))
        for earlier in normalized:
            if earlier==chosen and len(chosen)%2:return 0,None
            if earlier>chosen and len(earlier)%2 and len(chosen)%2:phase=-phase
        normalized.append(chosen)
    return phase,tuple(sorted(normalized))


def conjugate(expression):
    result=defaultdict(int)
    for word,value in expression.items():
        sign,key=canonical_multi(tuple(trace[::-1] for trace in word))
        if sign:
            phase=(-1)**sum(len(trace)*(len(trace)+1)//2 for trace in word)
            result[key]+=phase*sign*value
    return {key:value for key,value in result.items() if value}


@lru_cache(maxsize=16384)
def differential_word(word):
    result=defaultdict(int)
    position=0
    for j,trace in enumerate(word):
        for k,(first,second,theta) in enumerate(trace):
            if theta:raise ValueError("The pure native differential received a flavour jet")
            for a in range(first+1):
                for b in range(second+1):
                    if a+b==0 or (a,b)==(first,second):continue
                    inserted=((a,b,()),(first-a,second-b,()))
                    sign,key=canonical_multi(word[:j]+(trace[:k]+inserted+trace[k+1:],)+word[j+1:])
                    if sign:result[key]+=(-1)**position*sign
            position+=1
    return {key:value for key,value in result.items() if value}


def differential(expression):
    result=defaultdict(int)
    for word,coefficient in expression.items():
        for key,value in differential_word(word).items():result[key]+=coefficient*value
    return {key:value for key,value in result.items() if value}


@lru_cache(maxsize=32768)
def preceding(mask):
    if not mask:return 0
    first=mask & -mask
    return (first-1)^preceding(mask-first)


def multiply(first,second):
    result=defaultdict(int)
    for (even,left),coefficient in first.items():
        if even:raise ValueError("A pure Cartan polynomial has an even variable")
        before=preceding(left)
        for (other,right),value in second.items():
            if other:raise ValueError("A pure Cartan polynomial has an even variable")
            if not left & right:
                sign=(-1)**((before & right).bit_count())
                result[0,left|right]+=sign*coefficient*value
    return {key:value for key,value in result.items() if value}


class Diagonal:
    def __init__(self,colours,charge):
        if colours<3 or any(charge[2:]):raise ValueError("Pure native SU(N) charge required")
        self.colours=colours
        self.fields={}
        letters=[(a,b,()) for a in range(charge[0]+1) for b in range(charge[1]+1) if a or b]
        for j,letter in enumerate(letters):
            values=[{(0,1<<(j*(colours-1)+colour)):1} for colour in range(colours-1)]
            self.fields[letter]=values+[{key:-1 for value in values for key in value}]

    @lru_cache(maxsize=8192)
    def trace(self,trace):
        result=defaultdict(int)
        for colour in range(self.colours):
            expression={(0,0):1}
            for letter in trace:expression=multiply(expression,self.fields[letter][colour])
            for key,value in expression.items():result[key]+=value
        return {key:value for key,value in result.items() if value}

    @lru_cache(maxsize=512)
    def word(self,word):
        result={(0,0):1}
        for trace in word:result=multiply(result,self.trace(trace))
        return result

    def expression(self,expression):
        result=defaultdict(int)
        for word,coefficient in expression.items():
            for key,value in self.word(word).items():result[key]+=coefficient*value
        return {key:value for key,value in result.items() if value}
