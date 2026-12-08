#!/usr/bin/env python3
"""Complete native Sp identity spaces by exact character saturation.

Only exact Pfaffian identities are generated. Their modular independence
is compared with the complete rational identity character, so no sampled
finite evaluation frame or full formal cochain basis is constructed.
An unsaturated recipe stream is reported as unknown.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse
import json
import math
import shutil
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / 'algorithms/native_solver_20261204'),
                str(ROOT / 'algorithms/sp4_discovery_20261204')]
import sp3_native as native
import sp3_blocks
import minimal_relation_witness as diagrams
import pfaffian
from flint import fmpz, fmpz_mat, nmod_mat


class Unresolved(RuntimeError):
    """An exhausted budget or nonunit specialization is never a zero proof."""


def encode(row):
    return [[str(value), native.encoded(word)] for word, value in sorted(row.items()) if value]


def decode(row):
    return {native.decoded(word): int(value) for value, word in row if int(value)}


def content_dimensions(content, rank):
    counts = Counter(content)
    bosons = tuple(sorted((count for letter, count in counts.items()
                           if not native.is_ferm(letter)), reverse=True))
    fermions = tuple(sorted((count for letter, count in counts.items()
                             if native.is_ferm(letter)), reverse=True))
    stable_rank = max(len(content), rank)
    stable = int(native.multiplicity_parts(bosons, fermions, stable_rank))
    finite = int(native.multiplicity_parts(bosons, fermions, rank))
    assert 0 <= finite <= stable
    return {'boson_multiplicities': bosons, 'fermion_multiplicities': fermions,
            'stable_rank': stable_rank, 'stable_dimension': stable,
            'finite_dimension': finite, 'identity_dimension': stable - finite}


def add_independent(row, echelon, prime):
    """Return a unit pivot certificate, retaining the original input row."""
    values = {key: int(value) % prime for key, value in row.items() if int(value) % prime}
    while values:
        pivot = min(values)
        if pivot not in echelon:
            value = values[pivot]
            inverse = pow(value, -1, prime)
            echelon[pivot] = {key: entry * inverse % prime for key, entry in values.items()}
            return pivot, value
        factor = values[pivot]
        for key, value in echelon[pivot].items():
            changed = (values.get(key, 0) - factor * value) % prime
            if changed:
                values[key] = changed
            else:
                values.pop(key, None)
    return None


def substitute(row, placeholder, replacements):
    """Insert a homogeneous adjoint-valued polynomial into one unique slot."""
    result = Counter()
    for word, coefficient in row.items():
        places = [(i, j) for i, trace in enumerate(word) for j, letter in enumerate(trace)
                  if letter == placeholder]
        if len(places) != 1:
            raise ValueError('The homogeneous placeholder must occur exactly once')
        i, j = places[0]
        for replacement, factor in replacements:
            changed = word[:i] + (word[i][:j] + tuple(replacement) + word[i][j + 1:],) + word[i + 1:]
            sign, canonical = native.canonical(changed)
            if sign:
                result[canonical] += coefficient * factor * sign
    return {word: value for word, value in result.items() if value}


def _placeholder(letters, parity):
    order = max((letter[0] for letter in letters), default=0) + 1
    return (order, 0, () if parity else (0,))


def structured_relations(rank, content, leading=False):
    """Efficient exact generators at the first two identity lengths.

    Minimal Pfaffians and their graded commutator substitutions are drawn
    from generic existing diagram definitions. Completeness is not assumed.
    The independent port engine below supplies additional exact generators.
    """
    minimum = 2 * rank + 2
    if len(content) == minimum:
        for pair_word in sorted(diagrams.pair_words(content)):
            row = {pair_word: 1} if leading else dict(diagrams.pfaffian_relation(pair_word))
            yield row, {
                'kind': 'minimal-pfaffian', 'pair_word': native.encoded(pair_word)}
    elif len(content) == minimum + 1:
        pairs = sorted(set(combinations(content, 2)))
        for left, right in pairs:
            if left == right and not native.is_ferm(left):
                continue
            remaining = list(content)
            remaining.remove(left)
            remaining.remove(right)
            placeholder = _placeholder(content, (int(native.is_ferm(left)) + int(native.is_ferm(right))) % 2)
            remaining.append(placeholder)
            backward = -(-1) ** (int(native.is_ferm(left)) * int(native.is_ferm(right)))
            replacements = (((left, right), 1), ((right, left), backward))
            for pair_word in sorted(diagrams.pair_words(tuple(sorted(remaining)))):
                base = {pair_word: 1} if leading else dict(diagrams.pfaffian_relation(pair_word))
                yield substitute(base, placeholder, replacements), {
                    'kind': 'commutator-pfaffian', 'pair_word': native.encoded(pair_word),
                    'placeholder': placeholder, 'left': left, 'right': right}
            diagrams.pfaffian_relation.cache_clear()


def reconstruct_recipe(rank, recipe):
    kind = recipe['kind']
    if kind in ('minimal-pfaffian', 'commutator-pfaffian'):
        word = native.decoded(recipe['pair_word'])
        if len(word) != rank + 1 or any(len(trace) != 2 for trace in word):
            raise ValueError('Recipe does not have the stated Pfaffian order')
        row = dict(diagrams.pfaffian_relation(word))
        if kind == 'commutator-pfaffian':
            def letter(value):
                return int(value[0]), int(value[1]), tuple(value[2])
            placeholder, left, right = (letter(recipe[key]) for key in ('placeholder', 'left', 'right'))
            backward = -(-1) ** (int(native.is_ferm(left)) * int(native.is_ferm(right)))
            row = substitute(row, placeholder, (((left, right), 1), ((right, left), backward)))
        return row
    if kind == 'port-pfaffian':
        content = tuple((a, b, tuple(theta)) for a, b, theta in recipe['content'])
        return pfaffian.relation(rank, content, recipe['selected_vertices'],
            recipe['remaining_matching'], native.canonical, native.is_ferm)
    raise ValueError('Unknown exact identity recipe')


def raw_content_basis(rank, content, prime, seed, extra_recipes=1024, leading=False, decorated=False,
                      minimum_traces=None):
    dimensions = content_dimensions(content, rank)
    target = dimensions['identity_dimension']
    cutoff = (rank + 1 if leading else 0) if minimum_traces is None else minimum_traces
    if cutoff < 0 or (cutoff and not leading):
        raise ValueError('A nonnegative trace cutoff requires projected-coordinate mode')
    if leading and cutoff != rank + 1 and not decorated:
        raise ValueError('General trace cutoffs require the decorated projection generator')
    allowed = (2 * rank + 2, 2 * rank + 3, 2 * rank + 4) if decorated else (2 * rank + 2, 2 * rank + 3)
    if leading and target and len(content) not in allowed:
        raise ValueError('Leading-coordinate mode is outside the implemented identity lengths')
    rows, recipes, pivots, pivot_values, echelon = [], [], [], [], {}
    tried = 0

    def accept(row, recipe):
        nonlocal tried
        tried += 1
        if not row:
            return
        if any(tuple(sorted(letter for trace in word for letter in trace)) != content for word in row):
            raise AssertionError('A generator changed exact letter content')
        pivot = add_independent(row, echelon, prime)
        if pivot is not None:
            rows.append(row)
            recipes.append(recipe)
            pivots.append(pivot[0])
            pivot_values.append(pivot[1])
            if len(rows) > target:
                raise AssertionError('Exact identities exceed the complete character codimension')

    if target:
        if decorated:
            import decorated_pfaffian
            stream = decorated_pfaffian.relations(rank, content, leading, cutoff)
        else:
            stream = structured_relations(rank, content, leading)
        for row, recipe in stream:
            accept(row, recipe)
            if len(rows) == target:
                break
    if len(rows) < target:
        for recipe in pfaffian.recipes(rank, content, seed, extra_recipes):
            recipe = {'kind': 'port-pfaffian', 'content': content, **recipe}
            row = pfaffian.relation(rank, content, recipe['selected_vertices'],
                recipe['remaining_matching'], native.canonical, native.is_ferm)
            if leading:
                row = {word: value for word, value in row.items() if len(word) >= cutoff}
            accept(row, recipe)
            if len(rows) == target:
                break
    info = {**dimensions, 'content': content, 'tested_recipes': tried,
        'selected_rows': len(rows), 'complete': len(rows) == target,
        'pivot_words': [native.encoded(word) for word in pivots],
        'pivot_values': pivot_values,
        'unit_minor_determinant': math.prod(pivot_values) % prime,
        'prime': prime,
        'row_representation': 'maximum-trace-projection' if leading else 'complete-polynomial',
        'minimum_retained_trace_count': cutoff,
        'decorated_generators': decorated}
    return rows, recipes, info


def operation(row, operator, modulus=None):
    result = Counter()
    for word, coefficient in row.items():
        for changed, value in native.raising(word, operator).items():
            result[changed] += coefficient * value
    if modulus:
        return {word: value % modulus for word, value in result.items() if value % modulus}
    return {word: value for word, value in result.items() if value}


def equation_basis(columns, prime):
    """Original integer equations and a nonzero row/column minor."""
    equations = defaultdict(dict)
    for column, values in enumerate(columns):
        for key, value in values.items():
            if value:
                equations[key][column] = int(value)
    echelon, keys, selected, pivots, values = {}, [], [], [], []
    for key, row in sorted(equations.items()):
        pivot = add_independent(row, echelon, prime)
        if pivot is not None:
            keys.append(key)
            selected.append(row)
            pivots.append(pivot[0])
            values.append(pivot[1])
    return selected, {'rank': len(selected), 'keys': keys, 'pivot_columns': pivots,
                      'pivot_values': values, 'unit_minor_determinant': math.prod(values) % prime}


def modular_kernel(equations, columns, prime):
    matrix = nmod_mat(len(equations), columns,
        [row.get(j, 0) % prime for row in equations for j in range(columns)], prime)
    reduced, rank = matrix.rref()
    pivots = []
    cursor = 0
    for i in range(rank):
        while not reduced[i, cursor]:
            cursor += 1
        pivots.append(cursor)
        cursor += 1
    free = sorted(set(range(columns)) - set(pivots))
    result = []
    for column in free:
        row = {column: 1}
        for i, pivot in enumerate(pivots):
            value = -int(reduced[i, column]) % prime
            if value:
                row[pivot] = value
        result.append(row)
    assert len(result) == columns - rank
    return result


def combine_mod(rows, coefficients, prime):
    result = native.combine(rows, coefficients)
    return {key: value % prime for key, value in result.items() if value % prime}


def highest_basis(rows, expected, prime, exact=False):
    columns = []
    for row in rows:
        columns.append({(operator, word): value for operator in (1, 2, 3)
                        for word, value in operation(row, operator).items()})
    equations, certificate = equation_basis(columns, prime)
    if certificate['rank'] != len(rows) - expected:
        raise Unresolved('Highest-weight modular rank did not saturate its exact character bound')
    modular_recipes = modular_kernel(equations, len(rows), prime)
    for recipe in modular_recipes:
        assert not combine_mod(columns, recipe, prime)
    modular_rows = [combine_mod(rows, recipe, prime) for recipe in modular_recipes]
    exact_rows, exact_recipes = [], []
    if exact:
        matrix = fmpz_mat(len(equations), len(rows),
            [row.get(j, 0) for row in equations for j in range(len(rows))])
        kernel, count = matrix.nullspace()
        assert count == expected
        for column in range(count):
            recipe = [int(kernel[i, column]) for i in range(len(rows))]
            divisor = math.gcd(*recipe)
            recipe = [value // divisor for value in recipe]
            assert not native.combine(columns, recipe), 'The full literal raising map must annihilate every lift'
            exact_rows.append(native.combine(rows, recipe))
            exact_recipes.append(recipe)
    certificate['keys'] = [[operator, native.encoded(word)] for operator, word in certificate['keys']]
    return modular_rows, {'complete_highest_dimension': expected,
        'raising_minor': certificate, 'modular_kernel_recipes': modular_recipes,
        'modular_coefficients_are_not_literal_exact_highest_vectors': True,
        'exact_lift_recipes': exact_recipes,
        'all_literal_raising_equations_checked': exact,
        'exact_rows': [encode(row) for row in exact_rows]}, exact_rows


def build(rank, weight, length, output, prime=1000003, seed=41611,
          extra_recipes=1024, exact=False, q_image=True, leading=False, decorated=False,
          minimum_traces=None, projection_only=False):
    if rank < 3 or not fmpz(prime).is_prime() or len(weight) != 5 or min(weight) < 0:
        raise ValueError('Require rank at least three, nonnegative native weight and prime modulus')
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    started = time.monotonic_ns()
    cutoff = (rank + 1 if leading else 0) if minimum_traces is None else minimum_traces
    if projection_only and not leading:
        raise ValueError('Projection-only packets require a declared fixed trace-count projection')
    stable_rank = max(length, rank)
    stable = sp3_blocks.dimensions(tuple(weight), length, stable_rank, native)
    finite = sp3_blocks.dimensions(tuple(weight), length, rank, native)
    dimensions = {key: stable.get(key, 0) - finite.get(key, 0) for key in set(stable) | set(finite)}
    assert all(value >= 0 for value in dimensions.values())
    grouped, grouped_recipes, content_records, provenance = defaultdict(list), defaultdict(list), [], []
    for index, content in enumerate(native.contents(tuple(weight), length)):
        rows, recipes, info = raw_content_basis(rank, content, prime,
            seed + 104729 * index, extra_recipes, leading, decorated, cutoff)
        content_records.append(info)
        if not info['complete']:
            native.save_json(output / 'incomplete.json', {'status': 'unknown', 'content': info})
            raise Unresolved('Raw identity recipes did not saturate the complete character codimension')
        key = sp3_blocks.content_skeleton(content)
        offset = len(grouped[key])
        grouped[key].extend(rows)
        grouped_recipes[key].extend(recipes)
        provenance.append({'content_index': index, 'skeleton': key,
            'skeleton_offset': offset, 'recipes': recipes})
        if rows:
            print(json.dumps({'stage': 'raw_identity_saturation', 'content_index': index,
                'identity_dimension': len(rows), 'tested_recipes': info['tested_recipes'],
                'wall_ns': time.monotonic_ns() - started}), flush=True)
    blocks, highest, exact_highest, expanded_count = [], [], [], 0
    for key in sorted(set(dimensions) | set(grouped)):
        rows = grouped.get(key, [])
        expected = dimensions.get(key, 0)
        if not rows and not expected:
            continue
        values, certificate, exact_values = highest_basis(rows, expected, prime, exact)
        if leading and not projection_only:
            used = {index for recipe in certificate['modular_kernel_recipes'] for index in recipe}
            used.update(index for recipe in certificate['exact_lift_recipes']
                        for index, value in enumerate(recipe) if value)
            if decorated:
                import decorated_pfaffian
                reconstruct = decorated_pfaffian.reconstruct
            else:
                reconstruct = reconstruct_recipe
            expanded = [reconstruct(rank, grouped_recipes[key][index]) if index in used else {}
                        for index in range(len(rows))]
            expanded_count += len(used)
            values = [combine_mod(expanded, recipe, prime)
                      for recipe in certificate['modular_kernel_recipes']]
            assert all(not operation(row, operator, prime) for row in values for operator in (1, 2, 3))
            exact_values = [native.combine(expanded, recipe) for recipe in certificate['exact_lift_recipes']]
            assert all(not operation(row, operator) for row in exact_values for operator in (1, 2, 3))
            certificate['exact_rows'] = [encode(row) for row in exact_values]
            certificate['modular_highest_rows'] = [encode(row) for row in values]
            certificate['expanded_raw_indices'] = sorted(used)
            certificate['raising_minor_coordinates'] = 'maximum-trace-projection'
        elif not projection_only:
            expanded_count += len(rows)
            certificate['raising_minor_coordinates'] = 'complete-polynomial'
        else:
            certificate['modular_projected_highest_rows'] = [encode(row) for row in values]
            certificate['raising_minor_coordinates'] = 'fixed-trace-count-projection'
            certificate['exact_rows_are_projection_coordinates'] = True
            certificate['all_literal_raising_equations_checked'] = False
            certificate['highest_weight_lift_proved_by_complete_rank_saturation'] = True
            if cutoff <= 1:
                expanded_count += len(rows)
        blocks.append({'skeleton': key, 'raw_rows': [encode(row) for row in rows],
                       'modular_highest_offset': len(highest), **certificate})
        highest.extend(values)
        exact_highest.extend(exact_values)
        print(json.dumps({'stage': 'highest_identity_saturation', 'raw_dimension': len(rows),
            'highest_dimension': expected, 'wall_ns': time.monotonic_ns() - started}), flush=True)
    assert len(highest) == sum(dimensions.values())
    receipt = {'schema': 'native-pfaffian-identity-saturation-v1', 'rank': rank,
        'weight': weight, 'length': length, 'prime': prime, 'seed': seed,
        'complete': True, 'raw_identity_dimension': sum(len(rows) for rows in grouped.values()),
        'complete_highest_identity_dimension': len(highest),
        'formal_cochain_basis_generated': False, 'finite_source_frame_generated': False,
        'leading_coordinate_mode': leading, 'full_source_identity_rows_expanded': expanded_count,
        'projection_only': projection_only, 'minimum_retained_trace_count': cutoff,
        'decorated_generators': decorated,
        'all_native_fermion_degrees_retained': True,
        'exact_highest_lifts': 0 if projection_only else len(exact_highest),
        'exact_highest_projection_rows': len(exact_highest) if projection_only else 0,
        'positive_cohomology_claim': False}
    if q_image:
        images = [{word: value % prime for word, value in native.q(row).items() if value % prime}
                  for row in highest]
        equations, image_certificate = equation_basis(images, prime)
        image_certificate['keys'] = [native.encoded(word) for word in image_certificate['keys']]
        outgoing_stable = native.dimensions(tuple(weight), length + 1, max(rank, length + 1))
        outgoing_finite = native.dimensions(tuple(weight), length + 1, rank)
        outgoing_identity = sum(outgoing_stable.values()) - sum(outgoing_finite.values())
        assert image_certificate['rank'] <= outgoing_identity
        receipt.update({'Q0_identity_image_rank_lower_bound': image_certificate['rank'],
            'complete_outgoing_identity_dimension': outgoing_identity,
            'fortuitous_dimension_upper_bound': outgoing_identity - image_certificate['rank'],
            'fortuitous_dimension_claim': 0 if image_certificate['rank'] == outgoing_identity else None,
            'status': 'proved-zero' if image_certificate['rank'] == outgoing_identity else 'unresolved',
            'Q0_image_minor': image_certificate})
    else:
        receipt['status'] = 'complete-identity-basis'
    packet = {'receipt': receipt, 'content_records': content_records,
              'provenance': provenance, 'blocks': blocks}
    receipt['packet_sha256'] = native.save_json(output / 'identity_packet.json.gz', packet)
    receipt['producer_sha256'] = native.sha256(__file__)
    receipt['pfaffian_sha256'] = native.sha256(HERE / 'pfaffian.py')
    receipt['wall_ns'] = time.monotonic_ns() - started
    native.save_json(output / 'receipt.json', receipt)
    print(json.dumps(receipt, sort_keys=True), flush=True)
    return packet


def auto_build(rank, weight, length, output, prime=1000003, seed=41611,
               extra_recipes=1024, exact=False, q_image=True, decorated=False):
    """Try the proved projection shortcut; preserve and fall back on failure."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    last = 2 * rank + (4 if decorated else 3)
    attempts = []
    packet = None
    if length <= last:
        try:
            packet = build(rank, weight, length, output / 'projection-attempt',
                prime, seed, extra_recipes, exact, q_image, True, decorated)
            selected = 'projection-attempt'
            attempts.append({'mode': 'projection', 'status': 'complete'})
        except Unresolved as error:
            attempts.append({'mode': 'projection', 'status': 'unknown', 'reason': str(error)})
            print(json.dumps({'stage': 'automatic_full_coordinate_fallback', 'reason': str(error)}), flush=True)
    if packet is None:
        selected = 'full-attempt'
        packet = build(rank, weight, length, output / selected,
            prime, seed, extra_recipes, exact, q_image, False, decorated)
        attempts.append({'mode': 'complete-polynomial', 'status': 'complete'})
    for filename in ('identity_packet.json.gz', 'receipt.json'):
        shutil.copyfile(output / selected / filename, output / filename)
    native.save_json(output / 'ROUTE.json', {'selected_attempt': selected,
        'attempts': attempts, 'automatic_fallback_does_not_change_task_scope': True})
    return packet


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, required=True)
    parser.add_argument('--weight', type=int, nargs=5, required=True)
    parser.add_argument('--length', type=int, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--prime', type=int, default=1000003)
    parser.add_argument('--seed', type=int, default=41611)
    parser.add_argument('--extra-recipes', type=int, default=1024)
    parser.add_argument('--exact', action='store_true')
    parser.add_argument('--no-q-image', action='store_true')
    parser.add_argument('--leading', action='store_true',
        help='Saturate raw and raising ranks in maximum-trace coordinates before full expansion')
    parser.add_argument('--decorated', action='store_true',
        help='Include product, cubic-adjoint and two-commutator identities two letters above minimal degree')
    parser.add_argument('--auto-fallback', action='store_true',
        help='Automatically retain an unknown projection attempt and retry with full polynomial coordinates')
    parser.add_argument('--minimum-traces', type=int,
        help='Retain every trace-count coordinate at or above this fixed cutoff')
    parser.add_argument('--projection-only', action='store_true',
        help='Return explicitly projected highest rows without expanding full identity polynomials')
    args = parser.parse_args()
    if args.auto_fallback:
        if args.projection_only or args.minimum_traces is not None:
            parser.error('Use filtered_quotient.py for adaptive projection-only execution')
        auto_build(args.rank, tuple(args.weight), args.length, args.output, args.prime,
            args.seed, args.extra_recipes, args.exact, not args.no_q_image, args.decorated)
    else:
        build(args.rank, tuple(args.weight), args.length, args.output, args.prime,
            args.seed, args.extra_recipes, args.exact, not args.no_q_image, args.leading, args.decorated,
            args.minimum_traces, args.projection_only)
