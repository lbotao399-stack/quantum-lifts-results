"""Exact supercommutative normal form for Cartan evaluation only.

These identities do not hold for general noncommuting colour matrices.
They never alter the native source, its full Q0 image, or image features.
"""
from collections import Counter
from functools import lru_cache


def odd(letter):
    a, b, theta = letter
    assert a == b == 0 and theta
    return (len(theta) + 1) % 2


@lru_cache(maxsize=32768)
def trace_normal_form(trace):
    odd_letters = [letter for letter in trace if odd(letter)]
    if len(set(odd_letters)) != len(odd_letters):
        return 0, ()
    inversions = sum(first > second for i, first in enumerate(odd_letters)
                     for second in odd_letters[i + 1:])
    return (-1) ** inversions, tuple(sorted(trace))


@lru_cache(maxsize=32768)
def word_normal_form(word):
    coefficient, traces, odd_traces = 1, [], []
    for trace in word:
        sign, ordered = trace_normal_form(trace)
        if not sign:
            return 0, ()
        coefficient *= sign
        traces.append(ordered)
        if sum(odd(letter) for letter in ordered) % 2:
            odd_traces.append(ordered)
    if len(set(odd_traces)) != len(odd_traces):
        return 0, ()
    inversions = sum(first > second for i, first in enumerate(odd_traces)
                     for second in odd_traces[i + 1:])
    return coefficient * (-1) ** inversions, tuple(sorted(traces))


def polynomial_normal_form(row, prime):
    result = Counter()
    for word, coefficient in row.items():
        sign, ordered = word_normal_form(word)
        if sign:
            result[ordered] += sign * coefficient
    return {word: coefficient % prime for word, coefficient in result.items()
            if coefficient % prime}
