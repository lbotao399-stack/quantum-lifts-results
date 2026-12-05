#!/usr/bin/env python3
"""Complete identity quotient with only candidate relations fully expanded.

Every retained trace-count projection is certified injective on the complete
source and target identity spaces by character-saturating native minors.
Both spaces use the same cutoff. Q0 and universal Cartan preserve trace count.
An incomplete projection is retried at a lower cutoff, with all attempts kept.
"""
from collections import Counter
from pathlib import Path
import argparse
import json
import time

import identity_source as source
import identity_quotient as complete
import decorated_pfaffian
import universal_cartan
native = source.native


def projected_modular_rows(packet):
    if not packet['receipt'].get('projection_only'):
        raise ValueError('This solver requires explicitly projected identity packets')
    rows = [source.decode(row) for block in packet['blocks']
            for row in block['modular_projected_highest_rows']]
    assert len(rows) == packet['receipt']['complete_highest_identity_dimension']
    return rows


def projected_exact_rows(packet):
    rows, lifts = [], []
    for block in packet['blocks']:
        raw = [source.decode(row) for row in block['raw_rows']]
        _, certificate, values = source.highest_basis(raw,
            block['complete_highest_dimension'], packet['receipt']['prime'], exact=True)
        rows.extend(values)
        lifts.append(certificate['exact_lift_recipes'])
    return rows, lifts


def expand_candidate(packet, lifts, coefficients):
    rank = packet['receipt']['rank']
    recipes = {}
    for entry in packet['provenance']:
        key = tuple(tuple(value) for value in entry['skeleton'])
        recipes.setdefault(key, []).extend(entry['recipes'])
    cursor, result, provenance = 0, Counter(), []
    for block_index, (block, combinations) in enumerate(zip(packet['blocks'], lifts)):
        key = tuple(tuple(value) for value in block['skeleton'])
        local = coefficients[cursor:cursor + len(combinations)]
        cursor += len(combinations)
        raw_coefficients = Counter()
        for coefficient, recipe in zip(local, combinations):
            if coefficient:
                for index, value in enumerate(recipe):
                    if value:
                        raw_coefficients[index] += coefficient * value
        for index, coefficient in sorted(raw_coefficients.items()):
            if not coefficient:
                continue
            row = decorated_pfaffian.reconstruct(rank, recipes[key][index])
            for word, value in row.items():
                result[word] += coefficient * value
            provenance.append([block_index, index, str(coefficient)])
    assert cursor == len(coefficients)
    return {word: value for word, value in result.items() if value}, provenance


def solve_packets(previous, following, output, *, exact=True):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    started = time.monotonic_ns()
    first, second = previous['receipt'], following['receipt']
    for key in ('rank', 'weight', 'prime', 'minimum_retained_trace_count'):
        if first[key] != second[key]:
            raise ValueError('Complete projected identity packets must use the same sector, prime and cutoff')
    if not first['complete'] or not second['complete'] or second['length'] != first['length'] + 1:
        raise ValueError('Consecutive complete identity spaces are required')
    prime, cutoff = first['prime'], first['minimum_retained_trace_count']
    source_mod, target_mod = projected_modular_rows(previous), projected_modular_rows(following)
    boundary_mod = [{word: value % prime for word, value in native.q(row).items() if value % prime}
                    for row in source_mod]
    joint_mod = [{key: value % prime for key, value in universal_cartan.joint_image(row, native.q).items()
                  if value % prime} for row in target_mod]
    _, boundary_minor = source.equation_basis(boundary_mod, prime)
    _, joint_minor = source.equation_basis(joint_mod, prime)
    upper = len(target_mod) - boundary_minor['rank'] - joint_minor['rank']
    assert upper >= 0
    receipt = {'schema': 'native-filtered-identity-fortuity-v1', 'rank': first['rank'],
        'weight': first['weight'], 'source_length': first['length'], 'prime': prime,
        'minimum_retained_trace_count': cutoff,
        'source_highest_identity_dimension': len(source_mod),
        'target_highest_identity_dimension': len(target_mod),
        'projected_source_image_rank_lower_bound': boundary_minor['rank'],
        'projected_joint_target_rank_lower_bound': joint_minor['rank'],
        'initial_fortuitous_dimension_upper_bound': upper,
        'projected_boundary_minor': complete.encode_certificate(boundary_minor),
        'projected_joint_minor': complete.encode_certificate(joint_minor),
        'full_source_highest_rows_expanded': len(source_mod) if cutoff <= 1 else 0,
        'full_target_highest_basis_expanded': cutoff <= 1,
        'formal_cochain_basis_generated': False, 'finite_source_frame_generated': False,
        'formal_primitive_constructed': False,
        'stable_Cartan_injectivity_proof': 'REVIEW_STABLE_REVERSAL.md, sections 4-5'}
    packet = {'receipt': receipt}
    print(json.dumps({'stage': 'projected_quotient_bound', 'cutoff': cutoff,
        'source_identity_dimension': len(source_mod), 'target_identity_dimension': len(target_mod),
        'source_image_rank': boundary_minor['rank'], 'joint_rank': joint_minor['rank'],
        'upper_bound': upper, 'wall_ns': time.monotonic_ns() - started}), flush=True)
    if upper == 0:
        receipt.update(status='proved-zero', fortuitous_dimension=0,
            exact_source_identity_image_rank=boundary_minor['rank'],
            exact_joint_target_rank=joint_minor['rank'], full_candidates_expanded=0)
    elif not exact:
        receipt.update(status='unresolved', fortuitous_dimension=None, full_candidates_expanded=0)
    else:
        source_basis, source_lifts = projected_exact_rows(previous)
        target_basis, target_lifts = projected_exact_rows(following)
        boundaries = [native.q(row) for row in source_basis]
        joint = [universal_cartan.joint_image(row, native.q) for row in target_basis]
        boundary_kernel, exact_boundary = complete.exact_kernel(boundaries, prime)
        joint_kernel, exact_joint = complete.exact_kernel(joint, prime)
        boundary_rank = len(source_basis) - len(boundary_kernel)
        candidate_dimension = len(joint_kernel) - boundary_rank
        assert 0 <= candidate_dimension <= upper
        echelon = {}
        for row in boundaries:
            source.add_independent(row, echelon, prime)
        if len(echelon) != boundary_rank:
            raise source.Unresolved('Exact projected source basis has a bad prime specialization')
        candidates, candidate_combinations = [], []
        for combination in joint_kernel:
            row = native.combine(target_basis, combination)
            if source.add_independent(row, echelon, prime) is not None:
                candidates.append(row)
                candidate_combinations.append(combination)
        if len(candidates) != candidate_dimension:
            raise source.Unresolved('Projected quotient rank failed to reach its exact dimension')
        full_candidates, candidate_recipes = [], []
        for index, (projected, combination) in enumerate(zip(candidates, candidate_combinations)):
            row, provenance = expand_candidate(following, target_lifts, combination)
            if {word: value for word, value in row.items() if len(word) >= cutoff} != projected:
                raise AssertionError('Candidate full expansion disagrees with its certified exact projection')
            assert all(not source.operation(row, operator) for operator in (1, 2, 3))
            full_candidates.append(row)
            candidate_recipes.append(provenance)
            print(json.dumps({'stage': 'full_candidate_expansion', 'candidate': index,
                'terms': len(row), 'raw_recipes_used': len(provenance),
                'wall_ns': time.monotonic_ns() - started}), flush=True)
        residuals = [universal_cartan.joint_image(row, native.q) for row in full_candidates]
        residual_kernel, residual_certificate = complete.exact_kernel(residuals, prime)
        representatives = [native.combine(full_candidates, recipe) for recipe in residual_kernel]
        projected_representatives = [native.combine(candidates, recipe) for recipe in residual_kernel]
        assert all(not native.q(row) and not universal_cartan.cartan(row) for row in representatives)
        detectors, selected_boundaries, detector_minor = complete.separating_functionals(
            boundaries, projected_representatives, prime)
        # Detector coordinates are retained trace words, so evaluation on a
        # full representative must give exactly the same separating pairing.
        from fractions import Fraction
        for i, encoded_detector in enumerate(detectors):
            detector = {native.decoded(word): Fraction(value) for value, word in encoded_detector}
            assert [sum(detector.get(word, 0) * value for word, value in row.items())
                    for row in representatives] == [int(i == j) for j in range(len(representatives))]
        full_joint_rank = exact_joint['rank'] + residual_certificate['rank']
        assert len(representatives) == len(target_basis) - boundary_rank - full_joint_rank
        receipt.update(status='proved-relation-quotient' if representatives else 'proved-zero',
            fortuitous_dimension=len(representatives),
            exact_source_identity_image_rank=boundary_rank,
            exact_projected_joint_target_rank=exact_joint['rank'],
            exact_full_candidate_residual_rank=residual_certificate['rank'],
            exact_joint_target_rank=full_joint_rank,
            full_candidates_expanded=len(full_candidates),
            full_candidate_highest_Q0_Cartan_checks=True,
            exact_detectors_annihilate_complete_source_identity_image=True,
            exact_projected_boundary_certificate=complete.encode_certificate(exact_boundary),
            exact_projected_joint_certificate=complete.encode_certificate(exact_joint),
            full_residual_rank_certificate=complete.encode_certificate(residual_certificate))
        packet.update({'exact_projected_source_highest': [source.encode(row) for row in source_basis],
            'exact_projected_target_highest': [source.encode(row) for row in target_basis],
            'source_raw_to_highest_recipes': source_lifts, 'target_raw_to_highest_recipes': target_lifts,
            'projected_boundary_kernel': boundary_kernel, 'projected_joint_kernel': joint_kernel,
            'candidate_target_combinations': candidate_combinations,
            'full_candidate_raw_recipes': candidate_recipes,
            'full_candidates': [source.encode(row) for row in full_candidates],
            'full_residual_kernel': residual_kernel,
            'fortuitous_relation_representatives': [source.encode(row) for row in representatives],
            'identity_boundary_separating_functionals': detectors,
            'independent_projected_boundary_indices': selected_boundaries, 'detector_minor': detector_minor})
    if receipt.get('fortuitous_dimension') is not None and first['length'] % 2:
        receipt['exact_joint_source_rank'] = receipt['exact_source_identity_image_rank']
        receipt['source_universal_Cartan_zero_reason'] = 'Every odd total length multitrace has an odd length trace factor.'
    receipt['producer_sha256'] = native.sha256(__file__)
    receipt['wall_ns'] = time.monotonic_ns() - started
    digest = native.save_json(output / 'quotient_packet.json.gz', packet)
    native.save_json(output / 'receipt.json', {**receipt, 'packet_sha256': digest})
    print(json.dumps({key: value for key, value in receipt.items()
        if 'minor' not in key and 'certificate' not in key}), flush=True)
    return packet


def solve(rank, weight, length, output, prime=1000003, seed=41611,
          extra_recipes=1024, exact=True, maximum_cutoff=None):
    output, started = Path(output), time.monotonic_ns()
    output.mkdir(parents=True, exist_ok=True)
    maximum = rank + 1 if maximum_cutoff is None else maximum_cutoff
    if maximum < 0:
        raise ValueError('Trace-count cutoff cannot be negative')
    attempts, result = [], None
    for cutoff in range(maximum, -1, -1):
        attempt = output / ('trace-at-least-' + str(cutoff))
        try:
            recipe_budget = extra_recipes if cutoff == 0 else 0
            previous = source.build(rank, weight, length, attempt / 'source', prime,
                seed, recipe_budget, False, False, True, True, cutoff, True)
            following = source.build(rank, weight, length + 1, attempt / 'target', prime,
                seed, recipe_budget, False, False, True, True, cutoff, True)
            result = solve_packets(previous, following, attempt / 'quotient', exact=exact)
            attempts.append({'cutoff': cutoff, 'status': result['receipt']['status']})
            if result['receipt']['fortuitous_dimension'] is not None:
                break
        except source.Unresolved as error:
            result = None
            attempts.append({'cutoff': cutoff, 'status': 'unknown', 'reason': str(error)})
        native.save_json(output / 'ROUTE.json', {'attempts': attempts,
            'wall_ns': time.monotonic_ns() - started})
    if result is None:
        raise source.Unresolved('Every fixed trace-count projection exhausted its character/rank budget')
    receipt = {**result['receipt'], 'attempts': attempts, 'selected_directory': str(attempt.relative_to(output)),
               'pipeline_wall_ns': time.monotonic_ns() - started}
    native.save_json(output / 'receipt.json', receipt)
    native.save_json(output / 'ROUTE.json', {'attempts': attempts,
        'selected_directory': str(attempt.relative_to(output)), 'wall_ns': receipt['pipeline_wall_ns']})
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, required=True)
    parser.add_argument('--weight', type=int, nargs=5, required=True)
    parser.add_argument('--length', type=int, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--prime', type=int, default=1000003)
    parser.add_argument('--seed', type=int, default=41611)
    parser.add_argument('--extra-recipes', type=int, default=1024)
    parser.add_argument('--maximum-cutoff', type=int)
    parser.add_argument('--zero-only', action='store_true')
    args = parser.parse_args()
    solve(args.rank, tuple(args.weight), args.length, args.output, args.prime,
          args.seed, args.extra_recipes, not args.zero_only, args.maximum_cutoff)
