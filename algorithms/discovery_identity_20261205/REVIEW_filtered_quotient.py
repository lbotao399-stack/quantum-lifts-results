#!/usr/bin/env python3
"""Independent generic verifier for the filtered identity quotient.

Rebuilds projected Pfaffians directly from chord crossings and port cycles,
all complete characters, all raw/raising unit minors, selected Q0/Cartan
minors, full candidate recipes, and exact detector annihilation. No producer
or producer reduction code is imported. No target expected value is supplied.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import json
import os
import resource
import time

import REVIEW_positive_quotient as independent
from flint import fmpz_mat, nmod_mat

review, literal = independent.review, independent.literal
HERE, ROOT = review.HERE, review.ROOT
word, load, sha = review.word, review.load, review.sha


@lru_cache(maxsize=128)
def port_cycles(length, selected, fixed, minimum):
    """Independent graph expansion; signs use crossings, not recursive signs."""
    assert len(selected) == len(set(selected)) and len(selected) % 2 == 0
    assert tuple(sorted(selected)) == selected
    unused = set(range(2 * length)) - set(selected)
    used = [x for edge in fixed for x in edge]
    assert set(used) == unused and len(used) == len(set(used))
    assert all(a < b for a, b in fixed)
    result = []
    for variable in review.matchings(selected):
        crossings = sum(a < c < b < d or c < a < d < b
                        for i, (a, b) in enumerate(variable)
                        for c, d in variable[i + 1:])
        sign, mates = (-1) ** crossings, {}
        for a, b in variable + fixed:
            mates[a], mates[b] = b, a
        remaining, cycles = set(range(length)), []
        while remaining:
            start = incoming = 2 * min(remaining)
            cycle = []
            while True:
                vertex = incoming // 2
                assert vertex in remaining
                remaining.remove(vertex)
                cycle.append(vertex)
                outgoing = incoming ^ 1
                incoming = mates[outgoing]
                sign *= -1 if outgoing > incoming else 1
                if incoming == start:
                    break
            cycles.append(tuple(cycle))
        if len(cycles) >= minimum:
            result.append((tuple(cycles), sign))
    return tuple(result)


def contraction(letters, selected, fixed, cutoff, orientation=1):
    result = Counter()
    for cycles, sign in port_cycles(len(letters), selected, fixed, cutoff):
        order = tuple(index for cycle in cycles for index in cycle)
        sign *= orientation * (-1) ** sum(a > b and literal.odd(letters[a]) and literal.odd(letters[b])
                                         for i, a in enumerate(order) for b in order[i + 1:])
        traces = tuple(tuple(letters[index] for index in cycle) for cycle in cycles)
        canonical_sign, canonical = literal.canonical_literal(traces)
        if canonical_sign:
            result[canonical] += sign * canonical_sign
    return {w: c for w, c in result.items() if c}


@lru_cache(maxsize=4096)
def minimal(pair_word, cutoff):
    letters = tuple(x for trace in pair_word for x in trace)
    selected = tuple(range(0, 2 * len(letters), 2))
    fixed = tuple((2 * i + 1, 2 * i + 3) for i in range(0, len(letters), 2))
    return contraction(letters, selected, fixed, cutoff, (-1) ** len(pair_word))


def reconstruct(rank, recipe, cutoff):
    assert rank >= 3 and cutoff >= 0
    kind = recipe['kind']
    if kind == 'port-pfaffian':
        letters = tuple(map(independent.letter, recipe['content']))
        vertices = tuple(sorted(recipe['selected_vertices']))
        assert len(vertices) == len(set(vertices)) == 2 * rank + 2
        assert all(0 <= i < len(letters) for i in vertices)
        fixed = tuple(tuple(edge) for edge in recipe['remaining_matching'])
        return contraction(letters, tuple(2 * i for i in vertices), fixed, cutoff)
    assert kind in {'minimal-pfaffian', 'commutator-pfaffian', 'trace-product-pfaffian',
                    'cubic-pfaffian', 'double-commutator-pfaffian'}
    pair_word = word(recipe['pair_word'])
    assert len(pair_word) == rank + 1 and all(len(trace) == 2 for trace in pair_word)
    letters = tuple(x for trace in pair_word for x in trace)
    value = minimal(pair_word, max(0, cutoff - int(kind == 'trace-product-pfaffian')))
    if kind == 'trace-product-pfaffian':
        trace, result = tuple(map(independent.letter, recipe['trace'])), Counter()
        for w, coefficient in value.items():
            sign, canonical = literal.canonical_literal(w + (trace,))
            if sign:
                result[canonical] += coefficient * sign
        return {w: c for w, c in result.items() if c}
    if kind == 'commutator-pfaffian':
        entries = [recipe]
    elif kind == 'double-commutator-pfaffian':
        entries = recipe['substitutions']
    elif kind == 'cubic-pfaffian':
        entries = [recipe]
    else:
        entries = []
    placeholders = [independent.letter(entry['placeholder']) for entry in entries]
    assert len(placeholders) == len(set(placeholders))
    for entry in entries:
        placeholder = independent.letter(entry['placeholder'])
        assert letters.count(placeholder) == 1
        ordered = tuple(map(independent.letter, entry['ordered'])) if kind == 'cubic-pfaffian' else (
            independent.letter(entry['left']), independent.letter(entry['right']))
        assert literal.odd(placeholder) == sum(map(literal.odd, ordered)) % 2
        assert not any(x in placeholders for x in ordered)
        if kind == 'cubic-pfaffian':
            assert len(ordered) == 3
            reversal = (-1) ** sum(literal.odd(a) * literal.odd(b)
                                  for i, a in enumerate(ordered) for b in ordered[i + 1:])
            replacements = ((ordered, 1), (ordered[::-1], reversal))
        else:
            replacements = independent.commutator(*ordered)
        value = independent.substitute(value, placeholder, replacements)
    return value


def read_identities(path, checks):
    path = Path(path).resolve()
    receipt, packet_path = load(path / 'receipt.json'), path / 'identity_packet.json.gz'
    assert receipt['complete'] and receipt['projection_only']
    assert sha(packet_path) == receipt['packet_sha256']
    data = load(packet_path)
    rank, length, prime = (receipt[k] for k in ('rank', 'length', 'prime'))
    cutoff = receipt['minimum_retained_trace_count']
    keys = [tuple(tuple(v) for v in b['skeleton']) for b in data['blocks']]
    assert keys == sorted(set(keys))
    blocks = dict(zip(keys, data['blocks']))
    raw, recipes, contents = {}, {}, []
    for index, info in enumerate(data['content_records']):
        content = tuple(map(independent.letter, info['content']))
        contents.append(content)
        counts = Counter(content)
        bosons = tuple(sorted((v for k, v in counts.items() if not literal.odd(k)), reverse=True))
        fermions = tuple(sorted((v for k, v in counts.items() if literal.odd(k)), reverse=True))
        stable = review.characters.characters.gauge_multiplicity(bosons, fermions, max(rank, length))
        finite = review.characters.characters.gauge_multiplicity(bosons, fermions, rank)
        assert (stable, finite) == (info['stable_dimension'], info['finite_dimension'])
        assert stable - finite == info['identity_dimension'] == info['selected_rows']
        provenance = data['provenance'][index]
        assert provenance['content_index'] == index
        key = tuple(tuple(v) for v in provenance['skeleton'])
        values = []
        for j, recipe in enumerate(provenance['recipes']):
            offset = provenance['skeleton_offset'] + j
            rebuilt = reconstruct(rank, recipe, cutoff)
            assert rebuilt == review.row(blocks[key]['raw_rows'][offset])
            assert all(len(w) >= cutoff and tuple(sorted(x for trace in w for x in trace)) == content for w in rebuilt)
            assert (key, offset) not in raw
            raw[key, offset], recipes[key, offset] = rebuilt, recipe
            values.append(rebuilt)
            checks['projected_raw_coefficients'] += len(rebuilt)
            checks['recipe_' + recipe['kind']] += 1
        pivots = list(map(word, info['pivot_words']))
        assert len(values) == len(pivots) == stable - finite
        matrix = nmod_mat(len(values), len(values), [r.get(w, 0) % prime for r in values for w in pivots], prime)
        determinant = int(matrix.det()) if values else 1
        assert determinant and determinant == info['unit_minor_determinant']
        checks['raw_minor_entries'] += len(values) ** 2
    assert len(contents) == len(set(contents))
    assert set(contents) == review.exact_contents(receipt['weight'], length)
    stable = independent.highest_by_skeleton(max(rank, length), tuple(receipt['weight']), length)
    finite = independent.highest_by_skeleton(rank, tuple(receipt['weight']), length)
    modular, raising_blocks = [], []
    for key in keys:
        block = blocks[key]
        values = [raw[key, j] for j in range(len(block['raw_rows']))]
        dimension = stable.get(key, 0) - finite.get(key, 0)
        assert dimension == block['complete_highest_dimension']
        raising = [{(op, w): c for op in (1, 2, 3)
                    for w, c in literal.raising_literal(r, op).items()} for r in values]
        minor = block['raising_minor']
        assert minor['rank'] == len(values) - dimension
        independent.check_minor(raising, minor, prime, tagged=True)
        coordinates = [(op, word(w)) for op, w in minor['keys']]
        equations = [[r.get(k, 0) for r in raising] for k in coordinates]
        raising_blocks.append((values, equations, dimension))
        combinations = block['modular_kernel_recipes']
        assert len(combinations) == dimension
        coefficients = [{int(k): int(v) for k, v in c.items()} if isinstance(c, dict)
                        else dict(enumerate(c)) for c in combinations]
        matrix = nmod_mat(dimension, len(values), [r.get(j, 0) % prime for r in coefficients for j in range(len(values))], prime)
        assert matrix.rank() == dimension
        for j, c in enumerate(coefficients):
            r = review.combine(values, c, prime)
            assert r == review.row(block['modular_projected_highest_rows'][j])
            assert all(not {w: v % prime for w, v in literal.raising_literal(r, op).items() if v % prime}
                       for op in (1, 2, 3))
            modular.append(r)
        checks['raising_minor_entries'] += len(coordinates) ** 2
    assert len(modular) == sum(stable.values()) - sum(finite.values()) == receipt['complete_highest_identity_dimension']
    assert len(raw) == receipt['raw_identity_dimension']
    return {'path': packet_path, 'receipt': receipt, 'data': data, 'keys': keys,
            'raw': raw, 'recipes': recipes, 'modular': modular, 'raising_blocks': raising_blocks}


def selected_exact(packet, lifts, selected):
    result, offset = {}, 0
    assert len(lifts) == len(packet['keys'])
    for key, block, combinations in zip(packet['keys'], packet['data']['blocks'], lifts):
        assert len(combinations) == block['complete_highest_dimension']
        rows = [packet['raw'][key, j] for j in range(len(block['raw_rows']))]
        for j, c in enumerate(combinations):
            if offset + j in selected:
                assert len(c) == len(rows)
                value = review.combine(rows, c)
                assert all(not literal.raising_literal(value, op) for op in (1, 2, 3))
                result[offset + j] = value
        offset += len(combinations)
    assert set(result) == set(selected)
    return result


def main(args):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    args.quotient = args.quotient.resolve()
    if os.environ.get('QUANTUM_TRIAL_ENVELOPE') == '1':
        cpu_limit, memory_limit = resource.getrlimit(resource.RLIMIT_CPU), resource.getrlimit(resource.RLIMIT_AS)
        assert 0 < cpu_limit[0] <= cpu_limit[1] <= 14400
        assert 0 < memory_limit[0] <= memory_limit[1] <= 16 * 1024**3
        assert 0 < len(os.sched_getaffinity(0)) <= 4
    else:
        resource.setrlimit(resource.RLIMIT_CPU, (args.cpu_seconds, args.cpu_seconds))
        resource.setrlimit(resource.RLIMIT_AS, (args.memory_bytes, args.memory_bytes))
    checks = Counter()
    source, target = read_identities(args.source, checks), read_identities(args.target, checks)
    a, b = source['receipt'], target['receipt']
    for key in ('rank', 'weight', 'prime', 'minimum_retained_trace_count'):
        assert a[key] == b[key]
    assert a['length'] + 1 == b['length']
    cutoff, prime = a['minimum_retained_trace_count'], a['prime']
    path = args.quotient / 'quotient_packet.json.gz'
    saved, data = load(args.quotient / 'receipt.json'), load(path)
    assert sha(path) == saved['packet_sha256']
    for key in ('rank', 'weight', 'prime', 'minimum_retained_trace_count'):
        assert saved[key] == a[key]
    assert saved['source_length'] == a['length']
    boundary_certificate, joint_certificate = saved['projected_boundary_minor'], saved['projected_joint_minor']
    images = {j: literal.q_literal(source['modular'][j]) for j in boundary_certificate['pivot_columns']}
    joint = {j: independent.joint(target['modular'][j]) for j in joint_certificate['pivot_columns']}
    independent.check_minor(images, boundary_certificate, prime)
    independent.check_minor(joint, joint_certificate, prime, tagged=True)
    upper = len(target['modular']) - boundary_certificate['rank'] - joint_certificate['rank']
    assert upper == saved['initial_fortuitous_dimension_upper_bound']
    print(json.dumps({'stage': 'independent-projected-bases-and-minors', 'initial_upper': upper,
                      'wall_ns': time.monotonic_ns() - started}), flush=True)
    candidates, representatives, residual_rank = [], [], 0
    if upper:
        # Exact selected columns can strengthen the same independent bound.
        boundary_certificate = saved['exact_projected_boundary_certificate']
        joint_certificate = saved['exact_projected_joint_certificate']
        exact_source = selected_exact(source, data['source_raw_to_highest_recipes'], boundary_certificate['pivot_columns'])
        exact_target = selected_exact(target, data['target_raw_to_highest_recipes'], joint_certificate['pivot_columns'])
        images = {j: literal.q_literal(r) for j, r in exact_source.items()}
        joint = {j: independent.joint(r) for j, r in exact_target.items()}
        independent.check_minor(images, boundary_certificate, prime)
        independent.check_minor(joint, joint_certificate, prime, tagged=True)
        for encoded, entries in zip(data['full_candidates'], data['full_candidate_raw_recipes']):
            full = Counter()
            used = set()
            for block_index, raw_index, coefficient in entries:
                key = target['keys'][block_index]
                assert (key, raw_index) not in used
                used.add((key, raw_index))
                r = reconstruct(a['rank'], target['recipes'][key, raw_index], 0)
                for w, v in r.items():
                    full[w] += int(coefficient) * v
            full = {w: v for w, v in full.items() if v}
            assert full == review.row(encoded)
            assert all(not literal.raising_literal(full, op) for op in (1, 2, 3))
            projected = {w: v for w, v in full.items() if len(w) >= cutoff}
            assert not independent.joint(projected)
            candidates.append(full)
            checks['full_candidate_raw_recipes'] += len(used)
            checks['full_candidate_coefficients'] += len(full)
        assert len(candidates) == len(data['full_candidates']) == len(data['full_candidate_raw_recipes'])
        residuals = [independent.joint(r) for r in candidates]
        certificate = saved['full_residual_rank_certificate']
        independent.check_minor(residuals, certificate, prime, tagged=True)
        residual_rank = certificate['rank']
        kernel = data['full_residual_kernel']
        assert len(kernel) + residual_rank == len(candidates)
        assert all(len(c) == len(candidates) for c in kernel)
        matrix = fmpz_mat(len(kernel), len(candidates), [v for c in kernel for v in c])
        assert matrix.rank() == len(kernel)
        for c in kernel:
            r = review.combine(candidates, c)
            assert not independent.joint(r)
            representatives.append(r)
        assert representatives == [review.row(r) for r in data['fortuitous_relation_representatives']]
        detectors = [{word(w): Fraction(c) for c, w in d} for d in data['identity_boundary_separating_functionals']]
        assert len(detectors) == len(representatives)
        for i, detector in enumerate(detectors):
            assert all(len(w) >= cutoff for w in detector)
            independent.detector_annihilation(detector, source, checks)
            assert [sum(detector.get(w, 0) * v for w, v in r.items()) for r in representatives] == [int(i == j) for j in range(len(representatives))]
        checks['detector_coordinates'] = sum(map(len, detectors))
    bound = len(target['modular']) - boundary_certificate['rank'] - joint_certificate['rank'] - residual_rank
    # Independent primal-dual saturation proves the complete quotient even
    # without trusting the producer's projected quotient basis construction.
    assert bound == len(representatives) == saved['fortuitous_dimension']
    files = [Path(__file__), Path(independent.__file__), Path(review.__file__), Path(literal.__file__),
             review.CHARACTER, Path(review.characters.characters.__file__), HERE / 'REVIEW_STABLE_REVERSAL.md', HERE / 'REVIEW_LAZY_PROJECTION.md']
    result = {'passed': True, 'scope': 'Exact complete relation quotient only; no primitive or new-family claim',
        'rank': a['rank'], 'weight': a['weight'], 'source_length': a['length'], 'cutoff': cutoff,
        'source_highest_identity_dimension': len(source['modular']), 'target_highest_identity_dimension': len(target['modular']),
        'complete_even_highest_weight_sector_all_fermion_degrees': True,
        'source_identity_image_rank': boundary_certificate['rank'],
        'joint_target_rank': joint_certificate['rank'] + residual_rank,
        'exact_source_identity_image_rank': boundary_certificate['rank'],
        'exact_projected_target_joint_rank': joint_certificate['rank'], 'exact_full_residual_rank': residual_rank,
        'exact_full_target_joint_rank': joint_certificate['rank'] + residual_rank,
        'fortuitous_relation_quotient_dimension': bound, 'checks': dict(checks),
        'full_source_highest_expansions': 0, 'full_target_highest_basis_expansions': 0,
        'source_sha256': {str(p.relative_to(ROOT)): sha(p) for p in files},
        'packet_sha256': {str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p): sha(p)
                          for p in (source['path'], target['path'], path)},
        'inherited_trial_envelope': os.environ.get('QUANTUM_TRIAL_ENVELOPE') == '1',
        'actual_RLIMIT_CPU': list(resource.getrlimit(resource.RLIMIT_CPU)),
        'actual_RLIMIT_AS': list(resource.getrlimit(resource.RLIMIT_AS)),
        'wall_ns': time.monotonic_ns() - started, 'cpu_ns': time.process_time_ns() - cpu,
        'maximum_self_rss_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('passed', 'fortuitous_relation_quotient_dimension', 'wall_ns', 'cpu_ns')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--target', type=Path, required=True)
    parser.add_argument('--quotient', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--cpu-seconds', type=int, default=900)
    parser.add_argument('--memory-bytes', type=int, default=3 * 1024**3)
    main(parser.parse_args())
