"""Exact permutation characters on adjoint invariants of three families.

SU uses End(V)-1, Sp uses Sym^2(V), odd SO uses Lambda^2(V).
Even SO is deliberately unsupported: its epsilon sector is not trace-generated.
"""
from collections import Counter, defaultdict
from functools import cache
from math import factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
EXACT = ROOT/"algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/src"
sys.path.insert(0, str(EXACT))
from exact_dims import partitions, character, cycle_data


def validate_group(family, parameter):
    if family in ("SU", "Sp"):
        if parameter < 3:
            raise ValueError("This research driver admits SU/Sp parameters at least three only.")
    elif family == "SO":
        if parameter < 5 or parameter % 2 == 0:
            raise ValueError("Only odd SO(N), N>=5, is covered; even SO needs its epsilon sector.")
    else:
        raise ValueError("Supported families: SU, Sp, odd SO.")


def cycle_denominator(cycles):
    result = 1
    for length, multiplicity in Counter(cycles).items():
        result *= length**multiplicity*factorial(multiplicity)
    return result


@cache
def unitary_end_integral(cycles, size):
    """Integral of p_cycles(V) p_cycles(V*) over U(size)."""
    degree = sum(cycles)
    if size >= degree:
        return cycle_denominator(cycles)
    return sum(character(shape, cycles)**2 for shape in partitions(degree) if len(shape) <= size)


@cache
def invariant_trace(family, parameter, cycles):
    """Trace of a permutation of adjoint factors on the gauge invariants."""
    validate_group(family, parameter)
    if family == "SU":
        # A whole permutation cycle contributes Tr(ad(g)^k)=p_k p_-k-1.
        # Removing a cycle has sign -1, independently of the cycle length.
        terms = {(): 1}
        for length in cycles:
            following = defaultdict(int)
            for previous, coefficient in terms.items():
                following[tuple(sorted(previous+(length,), reverse=True))] += coefficient
                following[previous] -= coefficient
            terms = {key: value for key, value in following.items() if value}
        return sum(coefficient*unitary_end_integral(selected, parameter)
                   for selected, coefficient in terms.items())
    degree = sum(cycles)
    if family == "Sp":
        shapes = [tuple(entry for row in half for entry in (row, row))
                  for half in partitions(degree) if len(half) <= parameter]
        doubling_sign = 1
    else:
        # For odd dimension, an epsilon tensor has odd defining degree;
        # the full adjoint tensor has degree 2*degree, hence no epsilon sector.
        shapes = [tuple(2*row for row in half) for half in partitions(degree)
                  if len(half) <= parameter]
        doubling_sign = -1
    terms = {(): 1}
    for length in cycles:
        following = defaultdict(int)
        for previous, coefficient in terms.items():
            following[tuple(sorted(previous+(length, length), reverse=True))] += coefficient
            following[tuple(sorted(previous+(2*length,), reverse=True))] += doubling_sign*coefficient
        terms = {key: value for key, value in following.items() if value}
    numerator = sum(coefficient*sum(character(shape, fundamental_cycles) for shape in shapes)
                    for fundamental_cycles, coefficient in terms.items())
    denominator = 2**len(cycles)
    assert numerator % denominator == 0
    return numerator//denominator


@cache
def multiplicity_parts(bosons, fermions, family, parameter):
    validate_group(family, parameter)
    terms = {(): 1}
    denominator = 1
    for count, odd in [(count, False) for count in bosons]+[(count, True) for count in fermions]:
        denominator *= factorial(count)
        following = defaultdict(int)
        for previous, coefficient in terms.items():
            for cycles, weight in cycle_data(count, odd):
                following[tuple(sorted(previous+cycles, reverse=True))] += coefficient*weight
        terms = {key: value for key, value in following.items() if value}
    numerator = sum(coefficient*invariant_trace(family, parameter, cycles)
                    for cycles, coefficient in terms.items())
    assert numerator % denominator == 0
    value = numerator//denominator
    assert value >= 0
    return value


def stable_parameter(family, length):
    return max(5, 2*length+1) if family == "SO" else max(3, length)


def casimir_controls():
    rows = []
    for family, parameter, generators in (
            ("SU", 3, (2, 3)), ("SU", 4, (2, 3, 4)),
            ("Sp", 3, (2, 4, 6)), ("Sp", 4, (2, 4, 6, 8)),
            ("SO", 5, (2, 4)), ("SO", 7, (2, 4, 6))):
        scalar = [1]+[0]*10
        exterior = [1]+[0]*10
        for degree in generators:
            for length in range(degree, 11):
                scalar[length] += scalar[length-degree]
            odd_degree = 2*degree-1
            for length in range(10, odd_degree-1, -1):
                exterior[length] += exterior[length-odd_degree]
        for length in range(11):
            symmetric_value = multiplicity_parts((length,) if length else (), (), family, parameter)
            exterior_value = multiplicity_parts((), (length,) if length else (), family, parameter)
            assert symmetric_value == scalar[length]
            assert exterior_value == exterior[length]
            rows.append(dict(family=family, parameter=parameter, length=length,
                             symmetric=symmetric_value, exterior=exterior_value))
    return rows
