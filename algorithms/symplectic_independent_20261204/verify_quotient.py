#!/usr/bin/env python3
"""Independently verify the complete symplectic quotient and its exact dual.

The differential is rederived here directly from the single-flavour Taylor
superfield: Q(c)=c*c and Q(phi)=c*phi-phi*c, with divided Taylor coefficients.
No production differential, contraction, projection or rank routine is imported.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import time

from flint import nmod_mat
from characters import dimension
from verify import act, canonical_product, decode_row, load, parity


@cache
def letter_action(letter):
    plus, minus, theta = letter
    assert theta in ((), (0,))
    result = []
    for left_plus in range(plus + 1):
        for left_minus in range(minus + 1):
            right_plus, right_minus = plus - left_plus, minus - left_minus
            if not theta:
                if left_plus + left_minus and right_plus + right_minus:
                    result.append((1, (left_plus, left_minus, ()),
                                   (right_plus, right_minus, ())))
            else:
                if left_plus + left_minus:
                    result.append((1, (left_plus, left_minus, ()),
                                   (right_plus, right_minus, (0,))))
                if right_plus + right_minus:
                    result.append((-1, (left_plus, left_minus, (0,)),
                                   (right_plus, right_minus, ())))
    return tuple(result)


def free_action(word):
    result, sign = Counter(), 1
    for index, letter in enumerate(word):
        for coefficient, left, right in letter_action(letter):
            result[word[:index] + (left, right) + word[index + 1:]] += sign * coefficient
        sign *= (-1) ** parity(letter)
    return {word: value for word, value in result.items() if value}


@cache
def word_action(words):
    result, preceding = Counter(), 0
    for trace_index, trace in enumerate(words):
        for index, letter in enumerate(trace):
            for coefficient, left, right in letter_action(letter):
                changed = words[:trace_index] + (trace[:index] + (left, right) + trace[index + 1:],) + words[trace_index + 1:]
                sign, value = canonical_product(changed)
                if sign:
                    result[value] += coefficient * sign * (-1) ** preceding
            preceding += parity(letter)
    return tuple((word, value) for word, value in result.items() if value)


def differential(polynomial):
    result = Counter()
    for word, coefficient in polynomial.items():
        for output, value in word_action(word):
            result[output] += coefficient * value
    return {word: value for word, value in result.items() if value}


def linear_combination(rows, coefficients):
    result = Counter()
    for index, coefficient in coefficients.items():
        for word, value in rows[index].items():
            result[word] += coefficient * value
    return {word: value for word, value in result.items() if value}


def add(left, right):
    result = Counter(left)
    result.update(right)
    return {word: value for word, value in result.items() if value}


def residue(value, prime):
    if isinstance(value, int):
        return value % prime
    value = Fraction(value)
    return value.numerator * pow(value.denominator, -1, prime) % prime


def modular_rank(rows, prime=1000003):
    """Build independent connected support components, then exact F_p ranks."""
    parents = list(range(len(rows)))

    def root(index):
        while index != parents[index]:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    owner = {}
    for index, row in enumerate(rows):
        for word, value in row.items():
            if not value:
                continue
            if word in owner:
                a, b = root(index), root(owner[word])
                if a != b:
                    parents[b] = a
            else:
                owner[word] = index
    components = defaultdict(list)
    for index, row in enumerate(rows):
        if row:
            components[root(index)].append(index)
    total, sizes = 0, []
    for indices in components.values():
        words = sorted({word for index in indices for word in rows[index]})
        matrix = nmod_mat([[residue(rows[index].get(word, 0), prime) for word in words]
                          for index in indices], prime)
        rank = matrix.rank()
        total += rank
        sizes.append([len(indices), len(words), rank])
    return total, sizes


def read_pickle(path):
    with gzip.open(path, 'rb') as handle:
        return pickle.load(handle)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@cache
def inventory(word):
    letters = [letter for trace in word for letter in trace]
    weight = (sum(letter[0] for letter in letters),
              sum(letter[1] for letter in letters)) + tuple(
                  sum(index in letter[2] for letter in letters) for index in range(3))
    return len(letters), weight


def main(directory, output):
    start = time.monotonic()
    source_data = load(directory / 'identities-9.json.gz')
    target_data = load(directory / 'identities-10.json.gz')
    weight = tuple(source_data['weight'])
    rank = source_data['rank']
    assert source_data['length'] == 9 and target_data['length'] == 10
    assert target_data['rank'] == rank and tuple(target_data['weight']) == weight
    sources = [decode_row(row) for row in source_data['relations']]
    targets = [decode_row(row) for row in target_data['relations']]
    formal = {length: read_pickle(directory / 'formal' / f'formal-Y{length}.pkl.gz')
              for length in (8, 9, 10)}
    checks = {}
    alphabet = {letter for data in formal.values() for row in data['rows']
                for words in row for trace in words for letter in trace}
    for letter in alphabet:
        squared = Counter()
        for coefficient, left, right in letter_action(letter):
            for word, value in free_action((left, right)).items():
                squared[word] += coefficient * value
        assert not any(squared.values()), ('letter nilpotence', letter)
    checks['literal_free_letter_nilpotence'] = len(alphabet)
    dims = {}
    inventory_counts = {}
    for length, data in formal.items():
        stable, _ = dimension(length, weight, length)
        finite, _ = dimension(rank, weight, length)
        dims[length] = {'stable': stable, 'finite': finite}
        assert len(data['rows']) == stable
        coordinate_words = {word for row in data['rows'] for word in row}
        inventory_counts[length] = len(coordinate_words)
        for word in coordinate_words:
            assert inventory(word) == (length, weight), ('incorrect native charge', length)
            assert canonical_product(word) == (1, word), ('noncanonical basis coordinate', length)
        for row in data['rows']:
            assert not act(row, True)
        basis_rank, _ = modular_rank(data['rows'])
        assert basis_rank == stable
        print('complete_basis', length, stable, finite, time.monotonic() - start, flush=True)
    images = {}
    for length in (8, 9):
        images[length] = []
        assert len(formal[length]['rows']) == len(formal[length]['images'])
        for index, (row, stored) in enumerate(zip(formal[length]['rows'], formal[length]['images'])):
            calculated = differential(row)
            assert calculated == stored, ('native differential mismatch', length, index)
            images[length].append(calculated)
            if index % 500 == 0:
                print('full_differential', length, index, time.monotonic() - start, flush=True)
    incoming, incoming_components = modular_rank(images[8])
    outgoing, outgoing_components = modular_rank(images[9])
    assert incoming + outgoing == dims[9]['stable']
    # The verified free-letter nilpotence proves the upper bound on both
    # ranks over Q. Their two modular lower bounds saturate that bound.
    checks['stable_incoming_rank'] = incoming
    checks['stable_outgoing_rank'] = outgoing
    source_images = [differential(row) for row in sources]
    for length, rows in ((9, sources), (10, targets)):
        assert len(rows) == dims[length]['stable'] - dims[length]['finite']
        for row in rows:
            assert not act(row, True)
            assert all(inventory(word) == (length, weight) for word in row)
    source_image_rank, _ = modular_rank(source_images)
    joint_outgoing_rank, joint_components = modular_rank(images[9] + targets)
    intersection_dimension = outgoing + len(targets) - joint_outgoing_rank
    print('modular_ranks', incoming, outgoing, source_image_rank,
          joint_outgoing_rank, intersection_dimension, time.monotonic() - start, flush=True)
    intersection = read_pickle(directory / 'quotient' / 'identity-intersection.pkl.gz')
    coefficients = intersection['coefficients']
    assert len(coefficients) == intersection_dimension
    assert len(intersection['representatives']) == len(intersection['defects']) == len(coefficients)
    coefficient_rank, _ = modular_rank(coefficients)
    assert coefficient_rank == intersection_dimension
    for index, (row, defect, expansion) in enumerate(zip(
            intersection['representatives'], intersection['defects'], coefficients)):
        assert differential(row) == defect, ('intersection differential', index)
        assert linear_combination(targets, expansion) == defect, ('identity expansion', index)
    # These independent exact preimages prove the lower intersection bound;
    # the independent augmented modular rank proves its matching upper bound.
    certificate = read_pickle(directory / 'quotient' / 'cohomology-certificate.pkl.gz')
    target_words = certificate['dual_words']
    all_pairings = []
    for dual in certificate['duals']:
        functional = {target_words[index]: Fraction(value) for index, value in dual['coefficients']}
        pair = lambda row: sum(value * functional.get(word, 0) for word, value in row.items())
        assert all(pair(row) == 0 for row in source_images)
        all_pairings.append([pair(differential(cycle)) for cycle in certificate['cycles']])
    assert all_pairings == [[Fraction(1)]]
    cycle = certificate['cycles'][0]
    assert not act(cycle, True)
    chosen = certificate['chosen_indices'][0]
    assert cycle == intersection['representatives'][chosen]
    # A nonzero exact functional on the complete 117-dimensional
    # intersection annihilates every Q(I9). Together with the modular lower
    # rank116, this fixes the exact rank116, not just a rank modulo a prime.
    assert source_image_rank + 1 == intersection_dimension
    projection = read_pickle(directory / 'quotient' / 'identity-projection.pkl.gz')
    assert len(projection['residuals']) == len(projection['preimages']) == len(targets)
    for index, (target, residual, expansion) in enumerate(zip(
            targets, projection['residuals'], projection['preimages'])):
        assert target == add(linear_combination(images[9], expansion), residual), (
            'complete projection identity', index)
    projection_rank, _ = modular_rank(projection['residuals'])
    assert projection_rank == len(targets) - intersection_dimension
    summary = {
        'passed': True,
        'directory': str(directory),
        'verifier_sha256': sha(Path(__file__)),
        'source_identity_sha256': sha(directory / 'identities-9.json.gz'),
        'target_identity_sha256': sha(directory / 'identities-10.json.gz'),
        'cohomology_certificate_sha256': sha(directory / 'quotient' / 'cohomology-certificate.pkl.gz'),
        'all_formal_basis_rows_independently_complete': dims,
        'complete_native_coordinate_inventories': inventory_counts,
        'all_coordinate_charges_and_canonical_signs_verified': True,
        'literal_free_letter_nilpotence_checks': len(alphabet),
        'complete_native_differential_rows': {length: len(rows) for length, rows in images.items()},
        'stable_incoming_rank_over_Q': incoming,
        'stable_outgoing_rank_over_Q': outgoing,
        'stable_middle_cohomology_dimension': 0,
        'independent_augmented_outgoing_rank_mod_1000003': joint_outgoing_rank,
        'exact_target_identity_intersection_dimension': intersection_dimension,
        'exact_source_identity_image_rank': source_image_rank,
        'exact_projection_rank': projection_rank,
        'complete_finite_cohomology_dimension': intersection_dimension - source_image_rank,
        'cycle_terms': len(cycle),
        'exact_dual_pairing': str(all_pairings[0][0]),
        'all_source_identity_dual_pairings_zero': True,
        'all_exact_intersection_preimages_verified': len(coefficients),
        'all_exact_projection_identities_verified': len(targets),
        'native_imports': [],
        'rank_arithmetic': 'Independent support components with FLINT finite-field arithmetic; characteristic-zero upper bounds from exact nilpotence, exact preimages and exact dual.',
        'scope': 'Complete classical finite cohomology and its fortuitous quotient; no primitive-family or quantum-lift claim.',
        'wall_seconds': round(time.monotonic() - start, 6),
        'cpu_seconds': round(resource.getrusage(resource.RUSAGE_SELF).ru_utime
                             + resource.getrusage(resource.RUSAGE_SELF).ru_stime, 6),
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    input_paths = [directory / 'identities-9.json.gz', directory / 'identities-10.json.gz']
    input_paths += [directory / 'formal' / f'formal-Y{length}.pkl.gz' for length in (8, 9, 10)]
    input_paths += [directory / 'quotient' / f'{name}.pkl.gz' for name in (
        'cohomology-certificate', 'identity-intersection', 'identity-projection')]
    summary['all_input_sha256'] = {str(path.relative_to(directory)): sha(path) for path in input_paths}
    summary['independent_support_code_sha256'] = {
        name: sha(Path(__file__).with_name(name)) for name in ('verify.py', 'characters.py')}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must remain enabled')
    main(args.directory, args.out)
