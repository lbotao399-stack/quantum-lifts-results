"""Deterministic complementary-contraction representatives at length 2N+3.

These candidates are used only to find explicit finite-identity preimages.
No completeness or obstruction claim relies on the orbit enumeration.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
import random


@lru_cache(None)
def paired_multisets(letters):
    if not letters:
        return ((),)
    answer=set()
    first=letters[0]
    for second in sorted(set(letters[1:])):
        remaining=list(letters[1:])
        remaining.remove(second)
        for rest in paired_multisets(tuple(remaining)):
            answer.add(tuple(sorted(((first,second),)+rest)))
    return tuple(sorted(answer))


def candidates(content):
    answer=set()
    for unmarked in sorted(set(content)):
        remaining=list(content)
        remaining.remove(unmarked)
        for left,right in combinations_with_replacement(sorted(set(remaining)),2):
            other=list(remaining)
            if left not in other:
                continue
            other.remove(left)
            if right not in other:
                continue
            other.remove(right)
            for pairs in paired_multisets(tuple(other)):
                answer.add((left,right)+tuple(value for pair in pairs for value in pair)+(unmarked,))
    return tuple(sorted(answer))


def interleaved(contents,seed):
    rng=random.Random(seed)
    blocks=[list(candidates(content)) for content in contents]
    for block in blocks:
        rng.shuffle(block)
    for position in range(max(map(len,blocks),default=0)):
        for block in blocks:
            if position<len(block):
                yield block[position]
