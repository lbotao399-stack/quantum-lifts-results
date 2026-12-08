"""Expand the native differential and flavour roots one trace factor at a time."""
from bisect import bisect_left
from collections import Counter
from functools import lru_cache


@lru_cache(maxsize=65536)
def parity(trace):
    return (trace.count(3) + trace.count(4) + trace.count(5)) % 2


@lru_cache(maxsize=262144)
def normal_trace(trace):
    """Least cyclic or reversed trace with its exterior and transpose signs."""
    n = len(trace)
    if n < 2:
        return 0, None
    odd = trace.count(3) + trace.count(4) + trace.count(5)
    transpose = (-1) ** (n + odd*(odd-1)//2)
    smallest = min(trace)
    best, sign = None, 0
    for oriented, current in ((trace, 1), (trace[::-1], transpose)):
        doubled = oriented + oriented
        for i, letter in enumerate(oriented):
            if letter == smallest:
                candidate = doubled[i:i+n]
                if best is None or candidate < best:
                    best, sign = candidate, current
                elif candidate == best and sign != current:
                    sign = 0
            if odd % 2 == 0 and 3 <= letter <= 5:
                current = -current
    return (sign, best) if sign else (0, None)


def vary_word(word):
    from fortuity.bmn.words import QLET

    sign = 1
    for i, letter in enumerate(word):
        for coefficient, pair in QLET.get(letter, ()):
            yield sign * coefficient, word[:i] + tuple(pair) + word[i+1:]
        if 3 <= letter <= 5:
            sign = -sign


@lru_cache(maxsize=1)
def check_square():
    for letter in range(7):
        square = Counter()
        for coefficient, pair in vary_word((letter,)):
            if parity(pair) == parity((letter,)):
                raise ArithmeticError("The native differential does not reverse parity")
            for factor, word in vary_word(pair):
                square[word] += coefficient * factor
        if any(square.values()):
            raise ArithmeticError("The native differential has nonzero square on a free letter")


@lru_cache(maxsize=32768)
def differential(trace):
    # The square of an odd derivation is an even derivation. Its value on
    # every trace product follows from its value on each of the seven letters.
    check_square()
    coefficients = Counter()
    for value, target in vary_word(trace):
        sign, word = normal_trace(target)
        if sign:
            coefficients[word] += sign * value
    return tuple((word, value) for word, value in coefficients.items() if value)


@lru_cache(maxsize=65536)
def root(trace, i, j):
    coefficients = Counter()
    for k, letter in enumerate(trace):
        if letter == j:
            value, target = 1, i
        elif letter == 3+i:
            value, target = -1, 3+j
        else:
            continue
        sign, word = normal_trace(trace[:k] + (target,) + trace[k+1:])
        if sign:
            coefficients[word] += sign * value
    return tuple((word, value) for word, value in coefficients.items() if value)


def substitute(others, position, trace):
    """Insert the replacement back in sorted order, keeping the graded exchange sign."""
    if not others:
        return 1, (trace,)
    target = bisect_left(others, trace)
    sign = 1
    if parity(trace):
        if target < len(others) and others[target] == trace:
            return 0, ()
        if sum(map(parity, others[min(position, target):max(position, target)])) % 2:
            sign = -1
    return sign, others[:target] + (trace,) + others[target:]


@lru_cache(maxsize=32768)
def action(word, indices):
    result = Counter()
    prefix_sign = 1
    for i, trace in enumerate(word):
        replacements = root(trace, *indices) if indices else differential(trace)
        if replacements:
            others = word[:i] + word[i+1:]
            for new_trace, coeff in replacements:
                sign, term = substitute(others, i, new_trace)
                if sign:
                    result[term] += prefix_sign * sign * coeff
        if not indices and parity(trace):
            prefix_sign = -prefix_sign
    return tuple((term, value) for term, value in result.items() if value)


def expand(source, indices=()):
    result = Counter()
    for word, coeff in source.items():
        for term, value in action(word, indices):
            result[term] += coeff * value
    return {term: value for term, value in result.items() if value}
