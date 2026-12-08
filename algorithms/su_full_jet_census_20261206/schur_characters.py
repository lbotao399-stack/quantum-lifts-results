"""Ordinary Taylor-weight characters of covariant diagrams on two even and three odd coordinates."""
from functools import cache


@cache
def partitions(size, maximum=None):
    if not size:
        return ((),)
    stop = size if maximum is None else min(size, maximum)
    return tuple((k, *tail) for k in range(stop, 0, -1) for tail in partitions(size-k, k))


def transpose(shape):
    return tuple(sum(i >= j for i in shape) for j in range(1, max(shape, default=0)+1))


def horizontal(short, long):
    return (len(short) <= len(long) <= len(short)+1 and
            all(long[i] >= k >= (long[i+1] if i+1 < len(long) else 0) for i,k in enumerate(short)))


@cache
def strips(shape, addition, exterior):
    old = transpose(shape) if exterior else shape
    return tuple(transpose(new) if exterior else new for new in partitions(sum(shape) + addition)
                 if horizontal(old, new))


@cache
def branching(weight, evens=2):
    if not weight:
        return {(): 1}
    previous = branching(weight[:-1], evens)
    if not weight[-1]:
        return previous
    result = {}
    for shape, count in previous.items():
        for new in strips(shape, weight[-1], len(weight) > evens):
            result[new] = result.get(new, 0) + count
    return result
