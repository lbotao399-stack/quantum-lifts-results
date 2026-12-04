#!/usr/bin/env python3
"""Expand the complete registered Pfaffian source and its first native image.

No target coefficient is supplied to this constructor.  The certificate contains
every trace of the finite-rank relation, every primitive source term, every image
term, every terminal homotopy term, and the literal adjoint variation extracted
from each matter-fermion term.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNTIME = ROOT / 'algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync'
DRIVERS = ROOT / 'algorithms/orthogonal_extremal_first_20261203/native_inputs'
os.environ['N4_TRACE_RUNTIME'] = str(RUNTIME)
sys.path.insert(0, str(DRIVERS))
import mixed_incoming as traces
from fortuity.full.letters import is_ferm
from fortuity.full.wordenum import multitraces_with_content
from orthogonal_glueball_first_pair import PfaffianCoefficient, PHI, GHOSTS
from orthogonal_glueball_second_pair import tree_split
from orthogonal_odd_trace_primitive import primitive
from rank_four_lowered_replay import Q1d_multi


def clean(expression):
    return {word: coefficient for word, coefficient in expression.items() if coefficient}


def add_scaled(output, expression, coefficient=1):
    for word, value in expression.items():
        output[word] += coefficient * value


def encode(expression):
    return [[word, str(coefficient)] for word, coefficient in sorted(expression.items()) if coefficient]


def source_type(word):
    second = [letter for trace in word for letter in trace
              if letter[0] + letter[1] + len(letter[2]) == 2]
    assert len(second) == 1
    assert sum(len(trace) for trace in word) + 1 == sum(
        a + b + len(theta) for trace in word for a, b, theta in trace)
    return ('matter_fermion' if len(second[0][2]) == 2 else
            'scalar_derivative' if len(second[0][2]) == 1 else 'gaugino_derivative')


def extract_variations(source):
    """Literal O_matter=sum_i Tr(psi_native_i f_native_i).

    Each row stores the open matrix word of f, its spectator traces and its
    coefficient after all cyclic and multi-trace Koszul signs.  Multiplication
    reconstructs the full original source exactly.  A physical psi_i uses the
    existing (-1)^i component dictionary, also recorded without rescaling S.
    """
    variations = [Counter() for _ in range(3)]
    matter = {}
    for word, coefficient in source.items():
        if source_type(word) != 'matter_fermion':
            continue
        matter[word] = coefficient
        k, j, psi = next((k, j, letter) for k, trace in enumerate(word)
                         for j, letter in enumerate(trace) if len(letter[2]) == 2)
        flavour = next(i for i in range(3) if i not in psi[2])
        active = word[k]
        before = sum(is_ferm(letter) for trace in word[:k] for letter in trace)
        prefix = sum(is_ferm(letter) for letter in active[:j])
        active_fermions = sum(map(is_ferm, active))
        sign = (-1) ** (before * active_fermions + prefix * (active_fermions - prefix))
        tail = active[j + 1:] + active[:j]
        spectators = word[:k] + word[k + 1:]
        assert sum(letter == PHI[flavour] for letter in tail) + sum(
            letter == PHI[flavour] for trace in spectators for letter in trace) == 1
        assert all(letter in GHOSTS + (PHI[flavour],) for letter in tail)
        assert all(letter in GHOSTS + (PHI[flavour],)
                   for trace in spectators for letter in trace)
        variations[flavour][tail, spectators] += coefficient * sign
    rebuilt = Counter()
    rows = []
    for flavour, expression in enumerate(variations):
        psi = (0, 0, tuple(i for i in range(3) if i != flavour))
        output = []
        for (tail, spectators), coefficient in sorted(clean(expression).items()):
            sign, word = traces.so_canon(((psi,) + tail,) + spectators)
            assert sign
            rebuilt[word] += coefficient * sign
            output.append({'matrix_word': tail, 'spectator_traces': spectators,
                           'native_coefficient': str(coefficient),
                           'physical_component_coefficient': str((-1) ** flavour * coefficient)})
        rows.append({'flavour_index': flavour, 'native_psi': psi, 'terms': output})
    assert clean(rebuilt) == matter
    return rows


def construct(power, colours, output):
    started = time.monotonic()
    clock = lambda: round(time.monotonic() - started, 3)
    content = tuple(sorted(PHI + GHOSTS * (power - 1)))
    cyclic = multitraces_with_content(content)
    basis = sorted({word for sign, word in map(traces.so_canon, cyclic) if sign})
    print('enumeration', power, len(cyclic), len(basis), clock(), flush=True)
    pfaffian = PfaffianCoefficient(1, power - 4)
    relation = {}
    source = Counter()
    for count, word in enumerate(basis, 1):
        coefficient = pfaffian.coefficient(word)
        if coefficient:
            relation[word] = coefficient
            add_scaled(source, primitive(word), coefficient)
        if count % 5000 == 0:
            print('relation_progress', power, count, len(relation), len(source), clock(), flush=True)
    source = clean(source)
    print('source', power, len(relation), len(source), clock(), flush=True)
    assert traces.q(source) == relation
    variations = extract_variations(source)
    types = {name: {word: coefficient for word, coefficient in source.items()
                    if source_type(word) == name}
             for name in ('matter_fermion', 'scalar_derivative', 'gaugino_derivative')}
    assert sum(map(len, types.values())) == len(source)
    print('tree_verified', power, {name: len(e) for name, e in types.items()}, clock(), flush=True)
    cases = []
    for n in colours:
        first = Counter()
        for word, coefficient in source.items():
            raw = Q1d_multi(word, n, 'SO_odd')
            if source_type(word) != 'matter_fermion':
                assert not raw
            for value, factor in raw.items():
                sign, canonical = traces.so_canon(value)
                if sign:
                    first[canonical] += coefficient * factor * sign
        first = clean(first)
        homotopy, section = Counter(), Counter()
        for word, coefficient in first.items():
            h, s = tree_split(word)
            add_scaled(homotopy, h, coefficient)
            add_scaled(section, s, coefficient)
        homotopy, section = clean(homotopy), clean(section)
        difference = Counter(first)
        difference.subtract(section)
        assert traces.q(homotopy) == clean(difference)
        correction = {word: -coefficient for word, coefficient in homotopy.items()}
        for word in correction:
            assert all(not theta for trace in word for _, _, theta in trace)
            assert not Q1d_multi(word, n, 'SO_odd')
        orientation, target = traces.so_canon((GHOSTS,) * power)
        assert set(section).issubset({target})
        original_coefficient = section.get(target, 0) / Fraction(orientation)
        case = {'defining_dimension': n, 'power': power, 'source_terms': len(source),
                'first_image': encode(first), 'first_image_terms': len(first),
                'first_correction': encode(correction), 'first_correction_terms': len(correction),
                'terminal_section': encode(section), 'original_target': (GHOSTS,) * power,
                'original_target_canonical_orientation': orientation,
                'original_target_coefficient': str(original_coefficient),
                'exact_tree_residual_zero': True,
                'all_positive_corrections_degree_forbidden': True}
        cases.append(case)
        print('case', n, power, len(first), len(correction), original_coefficient, clock(), flush=True)
    result = {'power': power, 'relation_degree': power + 5,
              'cyclic_words': len(cyclic), 'orthogonal_words': len(basis),
              'relation': encode(relation), 'relation_terms': len(relation),
              'source': encode(source), 'source_terms': len(source),
              'source_types': {name: len(expression) for name, expression in types.items()},
              'adjoint_variations': variations,
              'exact_tree_identity_verified': True,
              'cases': cases, 'wall_seconds': clock(),
              'max_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    data = json.dumps(result, separators=(',', ':'), sort_keys=True).encode() + b'\n'
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(gzip.compress(data, mtime=0))
    print('written', output, hashlib.sha256(output.read_bytes()).hexdigest(), clock(), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power', required=True, type=int, choices=(4, 5, 6))
    parser.add_argument('--colours', required=True, nargs='+', type=int)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    assert __debug__ and all(n < args.power + 5 for n in args.colours)
    construct(args.power, args.colours, args.out)
