"""Enumerate every ordered stable trace monomial by exact suffix counts.

The count is the full graded-symmetric trace-generator Hilbert coefficient.
Suffix coefficients prune only mathematically empty branches. There is no
colour evaluation, basis projection or omitted coordinate.
"""
from itertools import product
from math import prod

import numpy as np


def key(weight):
    return sum(weight),weight


def complete_ordered_basis(weight):
    weight=tuple(weight)
    if len(weight)!=5 or min(weight)<0:
        raise ValueError('A nonnegative five-degree native weight is required.')
    dimensions=tuple(value+1 for value in weight)
    generators=sorted((row for row in product(*(range(min(value,1)+1) if index<2 else range(value+1)
                                               for index,value in enumerate(weight)))
                       if sum(row)>0 and sum(row)%2==0),key=key)
    unit=np.zeros(dimensions,dtype=object)
    unit[(0,)*5]=1
    suffix=[None]*(len(generators)+1)
    suffix[-1]=unit
    for index in reversed(range(len(generators))):
        generator=generators[index]
        previous=suffix[index+1]
        following=previous.copy()
        maximum=min(value//step for value,step in zip(weight,generator) if step)
        if (generator[0]+generator[1])%2:
            maximum=min(maximum,1)
        for multiplicity in range(1,maximum+1):
            shift=tuple(multiplicity*step for step in generator)
            target=tuple(slice(step,value+1) for step,value in zip(shift,weight))
            source=tuple(slice(0,value+1-step) for step,value in zip(shift,weight))
            following[target]+=previous[source]
        suffix[index]=following
    dimension=int(suffix[0][weight])
    answers=[]

    def visit(index,remaining,selected):
        if not any(remaining):
            answers.append(selected)
            return
        while index<len(generators) and suffix[index][remaining]==suffix[index+1][remaining]:
            index+=1
        if index==len(generators):
            return
        generator=generators[index]
        maximum=min(value//step for value,step in zip(remaining,generator) if step)
        if (generator[0]+generator[1])%2:
            maximum=min(maximum,1)
        for number in range(maximum+1):
            following=tuple(value-number*step for value,step in zip(remaining,generator))
            if suffix[index+1][following]:
                visit(index+1,following,selected+(generator,)*number)

    visit(0,weight,())
    answers.sort(key=lambda word:tuple(map(key,word)))
    if len(answers)!=dimension or len(set(answers))!=dimension:
        raise ArithmeticError('Enumeration disagrees with exact Hilbert coefficient.')
    return tuple(answers),dimension
