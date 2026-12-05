#!/usr/bin/env python3
"""Complete fortuitous relation quotient using Q0 and universal Cartan.

The proof uses injectivity of universal Cartan on stable cohomology, stated
in REVIEW_STABLE_REVERSAL.md. A nonzero modular upper bound remains unknown
until exact rational kernels and a separating functional are verified.
"""
from pathlib import Path
import argparse
import gzip
import json
import math
import time

import identity_source as source
import decorated_pfaffian
import universal_cartan
from flint import fmpq_mat, fmpz_mat
native = source.native


def read_packet(path):
    path = Path(path)
    value = json.loads(gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_text())
    if not value['receipt']['complete']:
        raise ValueError('A complete identity-space packet is required')
    return value


def _recipe(value):
    return {int(index): int(coefficient) for index, coefficient in value.items()}


def modular_rows(packet):
    prime = packet['receipt']['prime']
    result = []
    for block in packet['blocks']:
        if 'modular_highest_rows' in block:
            result.extend(source.decode(row) for row in block['modular_highest_rows'])
        else:
            rows = [source.decode(row) for row in block['raw_rows']]
            result.extend(source.combine_mod(rows, _recipe(recipe), prime)
                          for recipe in block['modular_kernel_recipes'])
    assert len(result) == packet['receipt']['complete_highest_identity_dimension']
    return result


def exact_rows(packet):
    rank, prime = packet['receipt']['rank'], packet['receipt']['prime']
    recipes = {}
    for entry in packet['provenance']:
        key = tuple(tuple(value) for value in entry['skeleton'])
        recipes.setdefault(key, []).extend(entry['recipes'])
    result = []
    for block in packet['blocks']:
        expected = block['complete_highest_dimension']
        if len(block['exact_rows']) == expected:
            values = [source.decode(row) for row in block['exact_rows']]
        else:
            rows = [source.decode(row) for row in block['raw_rows']]
            _, certificate, values = source.highest_basis(rows, expected, prime, exact=True)
            if packet['receipt'].get('leading_coordinate_mode'):
                key = tuple(tuple(value) for value in block['skeleton'])
                combinations = certificate['exact_lift_recipes']
                used = {index for recipe in combinations for index, value in enumerate(recipe) if value}
                expanded = [decorated_pfaffian.reconstruct(rank, recipe) if index in used else {}
                            for index, recipe in enumerate(recipes[key])]
                values = [native.combine(expanded, recipe) for recipe in combinations]
        assert len(values) == expected
        assert all(not source.operation(row, operator) for row in values for operator in (1, 2, 3))
        result.extend(values)
    assert len(result) == packet['receipt']['complete_highest_identity_dimension']
    return result


def exact_kernel(columns, prime):
    """Exact kernel from a modularly selected minor, checked on every row."""
    equations, certificate = source.equation_basis(columns, prime)
    matrix = fmpz_mat(len(equations), len(columns),
        [row.get(j, 0) for row in equations for j in range(len(columns))])
    kernel, count = matrix.nullspace()
    combinations = []
    for column in range(count):
        recipe = [int(kernel[i, column]) for i in range(len(columns))]
        divisor = math.gcd(*recipe)
        recipe = [value // divisor for value in recipe]
        if native.combine(columns, recipe):
            raise source.Unresolved('A full exact nullspace check detected a bad modular specialization')
        combinations.append(recipe)
    assert count + certificate['rank'] == len(columns)
    return combinations, certificate


def encode_certificate(certificate):
    result = dict(certificate)
    result['keys'] = [[key[0], native.encoded(key[1])] if isinstance(key[0], str)
                      else native.encoded(key) for key in certificate['keys']]
    return result


def separating_functionals(boundaries, representatives, prime):
    echelon, selected = {}, []
    for index, row in enumerate(boundaries):
        if source.add_independent(row, echelon, prime) is not None:
            selected.append(index)
    rows = [boundaries[index] for index in selected] + representatives
    equations, certificate = source.equation_basis(rows, prime)
    if len(equations) != len(rows):
        raise source.Unresolved('The separating minor is singular at the registered prime')
    matrix = fmpq_mat(len(rows), len(rows),
        [equation.get(index, 0) for equation in equations for index in range(len(rows))])
    rhs = fmpq_mat(len(rows), len(representatives),
        [int(i == len(selected) + j) for i in range(len(rows)) for j in range(len(representatives))])
    coefficients = matrix.transpose().solve(rhs)
    result = []
    for column in range(len(representatives)):
        detector = {word: coefficients[index, column]
                    for index, word in enumerate(certificate['keys']) if coefficients[index, column]}
        assert all(sum(detector.get(word, 0) * value for word, value in row.items()) == 0
                   for row in boundaries)
        assert [sum(detector.get(word, 0) * value for word, value in row.items())
                for row in representatives] == [int(index == column) for index in range(len(representatives))]
        result.append([[str(value), native.encoded(word)] for word, value in sorted(detector.items())])
    return result, selected, encode_certificate(certificate)


def solve(source_packet_path, target_packet_path, output, exact_positive=True):
    started, output = time.monotonic_ns(), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    previous, following = read_packet(source_packet_path), read_packet(target_packet_path)
    first, second = previous['receipt'], following['receipt']
    if any(first[key] != second[key] for key in ('rank', 'weight', 'prime')) or second['length'] != first['length'] + 1:
        raise ValueError('The identity packets must be consecutive lengths of the same complete native sector')
    prime = first['prime']
    source_residues, target_residues = modular_rows(previous), modular_rows(following)
    boundary_residues = [{word: value % prime for word, value in native.q(row).items() if value % prime}
                         for row in source_residues]
    joint_residues = [{key: value % prime for key, value in universal_cartan.joint_image(row, native.q).items()
                      if value % prime} for row in target_residues]
    _, boundary_minor = source.equation_basis(boundary_residues, prime)
    _, joint_minor = source.equation_basis(joint_residues, prime)
    upper = len(target_residues) - boundary_minor['rank'] - joint_minor['rank']
    assert upper >= 0
    receipt = {'schema': 'native-identity-cartan-fortuity-v1', 'rank': first['rank'],
        'weight': first['weight'], 'source_length': first['length'], 'prime': prime,
        'source_highest_identity_dimension': len(source_residues),
        'target_highest_identity_dimension': len(target_residues),
        'source_identity_image_rank_lower_bound': boundary_minor['rank'],
        'joint_target_rank_lower_bound': joint_minor['rank'],
        'fortuitous_dimension_upper_bound': upper,
        'stable_Cartan_injectivity_proof': 'REVIEW_STABLE_REVERSAL.md, sections 4-5',
        'source_packet_sha256': native.sha256(source_packet_path),
        'target_packet_sha256': native.sha256(target_packet_path),
        'boundary_minor': encode_certificate(boundary_minor),
        'joint_minor': encode_certificate(joint_minor),
        'formal_cochain_basis_generated': False, 'finite_source_frame_generated': False,
        'formal_primitive_constructed': False, 'native_finite_representative_constructed': False}
    packet = {'receipt': receipt}
    if not upper:
        receipt.update(status='proved-zero', fortuitous_dimension=0)
    elif not exact_positive:
        receipt.update(status='unresolved', fortuitous_dimension=None)
    else:
        source_basis, target_basis = exact_rows(previous), exact_rows(following)
        boundaries = [native.q(row) for row in source_basis]
        joint_columns = [universal_cartan.joint_image(row, native.q) for row in target_basis]
        assert all(not native.q(row) and not universal_cartan.cartan(row) for row in boundaries)
        source_kernel, exact_boundary_certificate = exact_kernel(boundaries, prime)
        joint_kernel, exact_joint_certificate = exact_kernel(joint_columns, prime)
        image_rank = len(source_basis) - len(source_kernel)
        quotient_dimension = len(joint_kernel) - image_rank
        assert 0 <= quotient_dimension <= upper
        cycles = [native.combine(target_basis, recipe) for recipe in joint_kernel]
        assert all(not native.q(row) and not universal_cartan.cartan(row) for row in cycles)
        echelon = {}
        for row in boundaries:
            source.add_independent(row, echelon, prime)
        if len(echelon) != image_rank:
            raise source.Unresolved('The exact boundary lattice is not saturated at the registered prime')
        representatives, representative_recipes = [], []
        for row, recipe in zip(cycles, joint_kernel):
            if source.add_independent(row, echelon, prime) is not None:
                representatives.append(row)
                representative_recipes.append(recipe)
        if len(representatives) != quotient_dimension:
            raise source.Unresolved('The quotient separating rank does not attain its exact dimension')
        detectors, selected_boundaries, detector_minor = separating_functionals(boundaries, representatives, prime)
        packet.update({'exact_source_highest_identities': [source.encode(row) for row in source_basis],
            'exact_target_highest_identities': [source.encode(row) for row in target_basis],
            'full_exact_boundary_kernel': source_kernel, 'full_exact_joint_kernel': joint_kernel,
            'fortuitous_relation_representatives': [source.encode(row) for row in representatives],
            'representative_target_combinations': representative_recipes,
            'identity_boundary_separating_functionals': detectors,
            'independent_boundary_indices': selected_boundaries, 'detector_minor': detector_minor})
        receipt.update(status='proved-relation-quotient', fortuitous_dimension=quotient_dimension,
            exact_source_identity_image_rank=image_rank,
            exact_joint_kernel_dimension=len(joint_kernel),
            exact_boundary_rank_certificate=encode_certificate(exact_boundary_certificate),
            exact_joint_rank_certificate=encode_certificate(exact_joint_certificate),
            full_exact_Q0_and_Cartan_equations_checked=True,
            all_identity_boundaries_annihilated_by_exact_detectors=True)
    receipt['producer_sha256'] = native.sha256(__file__)
    receipt['universal_cartan_sha256'] = native.sha256(Path(universal_cartan.__file__))
    receipt['wall_ns'] = time.monotonic_ns() - started
    digest = native.save_json(output / 'quotient_packet.json.gz', packet)
    native.save_json(output / 'receipt.json', {**receipt, 'packet_sha256': digest})
    print(json.dumps({key: value for key, value in receipt.items() if 'minor' not in key and 'certificate' not in key}), flush=True)
    return packet


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--target', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--zero-only', action='store_true')
    args = parser.parse_args()
    solve(args.source, args.target, args.output, not args.zero_only)
