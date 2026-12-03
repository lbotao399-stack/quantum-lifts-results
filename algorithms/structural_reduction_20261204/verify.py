"""Independent, complete, exact checker for the registered third-page family.

The checker uses direct Q1 on every incident parent, independent signed
canonicalization and position-table transposition, the original ordered
trace-log recurrence, literal S multiplication, and a distinct-plane
Cartan assignment DP.  It never calls the candidate cyclic transfer,
binomial spectator formula, orbit-action shortcut, or Cartan partitioner.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import json
import resource
import sys
import time

from bootstrap import HERE, native
native()
sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
from flint import fmpq_mat
from so11_independent_algebra import canonical, differential, parity
from so11_independent_certificate import (
    commuting_basis, commuting_section, decode_first, encode_first,
    inverse_natural_by_position_table, native_word, ordered_section_words,
    tree_input_columns, validate_inverse_controls, verify_raising_frame,
)
from independent_cartan import verify_matrix
from raw_backend import IndependentDressedRelation, compile_backend, STATS
from authenticate import inputs as authenticate_inputs, loaded_sources


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')).encode() + b'\n'


def log(stage, **values):
    print(json.dumps({'stage': stage, 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      **values}, sort_keys=True), flush=True)


def independent_orbit(word, power):
    """Literal tensor permutation; no candidate orbit routine is used."""
    answers = {}
    for scalar_permutation in permutations(range(3)):
        determinant = (-1) ** sum(a > b for i, a in enumerate(scalar_permutation)
                                 for b in scalar_permutation[i + 1:])
        for swap in (False, True):
            coefficient = determinant * (-1) ** ((power - 3) * swap)
            factors = []
            for trace in word:
                letters = []
                for a, b, theta in trace:
                    indices = tuple(scalar_permutation[j] for j in theta)
                    coefficient *= (-1) ** sum(x > y for i, x in enumerate(indices)
                                               for y in indices[i + 1:])
                    letters.append((b, a, tuple(sorted(indices))) if swap
                                   else (a, b, tuple(sorted(indices))))
                factors.append(tuple(letters))
            orientation, term = canonical(tuple(factors))
            if not orientation:
                return word, 0
            value = coefficient * orientation
            if term in answers and answers[term] != value:
                return min(answers), 0
            answers[term] = value
    representative = min(answers)
    return representative, answers[representative]


def verify_scalar_source(record, power, colours):
    """Determinant expansion and every raising block, independently."""
    from orthogonal_glueball_first_pair import PfaffianCoefficient
    assert record['target_charges'] == [power, power, 0, 0, 0]
    assert record['ancestor_charges'] == [power - 3, power - 3, 3, 3, 3]
    assert record['colours'] == colours == power + 5
    assert record['pfaffian_degree'] == power + 9 > colours
    assert record['additional_identical_pm_paths'] == record['first_stratum_contracted_edges'] == power - 6
    assert record['requested_page'] == 3
    assert record['source_single_markers'] == [[0, 1, 2], [0, 1, 2]]
    triples = tuple(values for values in product(range(4), repeat=3) if sum(values) == 3)
    all_monomials = {sum(rows, ()) for rows in product(triples, repeat=3)}
    blocks = defaultdict(list)
    for word in all_monomials:
        blocks[tuple(sum(word[j::3]) for j in range(3))].append(word)
    assert len(all_monomials) == record['scalar_marker_monomials'] == 1000
    assert len(blocks) == len(record['raising_blocks'])
    total_rank, total_kernel = 0, 0
    seen = set()
    for block in record['raising_blocks']:
        weight = tuple(block['auxiliary_column_weight'])
        basis = tuple(tuple(word) for word in block['domain_monomials'])
        assert weight not in seen
        seen.add(weight)
        assert len(basis) == len(set(basis)) and set(basis) == set(blocks[weight])
        images, labels = [], set()
        for word in basis:
            image = Counter()
            for lower in (1, 2):
                for column in range(3):
                    count = word[3 * lower + column]
                    if count:
                        raised = list(word)
                        raised[3 * lower + column] -= 1
                        raised[3 * (lower - 1) + column] += 1
                        image[lower, tuple(raised)] += count
            images.append(image)
            labels.update(image)
        labels = sorted(labels)
        assert json.loads(json.dumps(labels)) == block['codomain_labels']
        rows = [[str(image.get(label, 0)) for image in images] for label in labels]
        assert rows == block['raising_matrix']
        matrix = fmpq_mat(rows)
        assert matrix.rank() == block['rank']
        total_rank += matrix.rank()
        total_kernel += len(basis) - matrix.rank()
        for vector in block['kernel']:
            values = {tuple(word): Fraction(value) for word, value in vector}
            assert set(values) <= set(basis)
            assert matrix * fmpq_mat([[str(values.get(word, 0))] for word in basis]) == fmpq_mat(matrix.nrows(), 1)
        assert len(block['kernel']) == len(basis) - matrix.rank()
    assert seen == set(blocks)
    assert total_rank == record['flavour_raising_rank'] == 999
    assert total_kernel == record['generated_singlet_dimension'] == len(record['projectors']) == 1
    native = PfaffianCoefficient(3, power - 6)
    projected = record['projectors'][0]
    assert {int(code): Fraction(value) for code, value in projected['differential_weights']} == native.weights
    polynomial = {}
    for code, value in native.weights.items():
        exponent = tuple((code >> (3 * i)) & 7 for i in range(9))
        polynomial[exponent] = Fraction(value, prod(factorial(n) for n in exponent))
    assert {tuple(word): Fraction(value) for word, value in projected['polynomial']} == polynomial
    diagonal = (3, 0, 0, 0, 3, 0, 0, 0, 3)
    assert polynomial[diagonal] == 1
    return {'complete_scalar_monomials': len(all_monomials), 'raising_rank': total_rank,
            'generated_singlet_dimension': total_kernel, 'original_determinant_weights': len(native.weights)}


def verify_adjoints(packet):
    from fortuity.full.letters import Q_letter
    from orthogonal_glueball_second_pair import first_score, predecessors
    from orthogonal_glueball_adjoint_replay import parents
    from orthogonal_glueball_first_pair import GHOSTS
    from rank_four_lowered_replay import Q1d_multi
    power, colours = packet['power'], packet['colours']
    original_phase, pure = canonical((GHOSTS,) * power)
    assert original_phase == (-1) ** power
    target_sign, pure_section = commuting_section(pure)
    first = {word: Fraction(first_score(colours, word)) for word in predecessors([pure])
             if first_score(colours, word)}
    second = {decode_first(word): Fraction(value) for word, value in packet['dual']['scores']}
    assert len(second) == len(packet['dual']['scores']) and all(second.values())
    records = []
    for order, current, lower in ((1, first, {pure: 1}), (2, second, first)):
        columns = sorted(tree_input_columns(current) | set(parents(lower, active_even=False)))
        digest = sha256()
        for word in columns:
            classical = sum(value * current.get(target, 0)
                            for target, value in differential({word: 1}, Q_letter).items())
            quantum = Fraction()
            for raw, value in Q1d_multi(word, colours, 'SO_odd').items():
                if order == 1:
                    sign, target = commuting_section(raw)
                    if sign and target == pure_section:
                        quantum += target_sign * sign * value
                else:
                    sign, target = canonical(raw)
                    if sign:
                        quantum -= sign * value * first.get(target, 0)
            assert classical == quantum, ('complete_adjoint_column', order, word, classical, quantum)
            digest.update(compact([word, str(classical), str(quantum)]))
        assert len(columns) == packet['complete_adjoint_column_counts'][order - 1]
        records.append({'order': order, 'complete_columns': len(columns),
                        'all_column_identity_sha256': digest.hexdigest()})
    return records


def independent_specs():
    """Every component of the eight proven defect-two path possibilities."""
    for pattern in (('pm', 'pm'), ('pm', 'ss'), ('ps', 'ms'), ('pm', 'ps'),
                    ('pm', 'ms'), ('pms',), ('pm',), ('closed',)):
        plus = 4 - sum('p' in kind or kind == 'closed' for kind in pattern)
        minus = 4 - sum('m' in kind or kind == 'closed' for kind in pattern)
        axes = sum(kind.count('s') for kind in pattern if kind != 'closed') + int('pms' in pattern)
        for indices in product(range(3), repeat=axes):
            for selected_plus in combinations(range(3), plus):
                for selected_minus in combinations(range(3), minus):
                    yield {'pattern': pattern, 'indices': indices,
                           'plus': selected_plus, 'minus': selected_minus}


def verify_relations(packet, relations, basis):
    power, colours = packet['power'], packet['colours']
    assert relations['power'] == power and relations['colours'] == colours
    assert tuple(tuple(tuple(trace) for trace in word) for word in relations['complete_stable_quotient_basis']) == basis
    assert len(basis) == relations['complete_stable_quotient_dimension']
    cartan_entries = verify_matrix(basis, relations['cartan_change'])
    change = fmpq_mat(relations['cartan_change'])
    assert change.rank() == len(basis)
    specs = list(independent_specs())
    assert len(specs) == len(relations['rows']) == 56
    metadata = relations['metadata']
    assert metadata['power'] == power and metadata['scalar_order'] == 2 and metadata['colours'] == colours
    assert metadata['ordinary_edges'] == power - 4
    assert metadata['required_ghost_count'] == 2 * power - 4
    assert metadata['maximum_ghost_count'] == 2 * power - 2
    assert metadata['ghost_capacity_defect'] == 2
    assert len(metadata['rows']) == 56
    assert relations['lower_whole_weight_relations'] == [0, 0]
    for grade in (0, 1):
        ordinary = 2 * power + grade - colours - 1
        assert 6 + 2 * ordinary < 2 * (power - grade)
    digest = sha256()
    entries = 0
    for index, (spec, row, meta) in enumerate(zip(specs, relations['rows'], metadata['rows'])):
        assert row['index'] == meta['native_core_index'] == index
        assert json.loads(json.dumps(spec)) == row['spec'] == meta['spec']
        assert row['additional_identical_pm_paths'] == meta['additional_identical_pm_paths'] == power - 6
        relation = IndependentDressedRelation(power, spec)
        assert relation.pf_degree == row['pfaffian_degree'] == meta['pfaffian_degree'] > colours
        ordered = [relation.commuting_coefficient(word) for word in basis]
        actual = fmpq_mat([[str(value) for value in ordered]]) * change
        assert [str(actual[0, j]) for j in range(len(basis))] == row['cartan'], ('whole_relation_Cartan', index)
        score = sum(Fraction(value) * relation.coefficient(tuple(tuple(trace) for trace in word))
                    for word, value in packet['dual']['scores'])
        assert score == Fraction(row['second_score']), ('whole_relation_dual', index, score)
        digest.update(compact([index, list(map(str, ordered)), row['cartan'], str(score)]))
        entries += len(basis) + len(packet['dual']['scores'])
        relation.clear()
        if (index + 1) % 8 == 0:
            log('independent_original_all_relation_coefficients', done=index + 1, total=len(specs))
    coordinates = fmpq_mat([row['cartan'] for row in relations['rows']])
    scores = fmpq_mat([[row['second_score']] for row in relations['rows']])
    rank = coordinates.rank()
    rows, columns = relations['selected_rows'], relations['selected_columns']
    assert rank == relations['relation_coordinate_rank'] == len(rows) == len(columns)
    assert len(set(rows)) == len(rows) and len(set(columns)) == len(columns)
    assert all(0 <= i < 56 for i in rows) and all(0 <= j < len(basis) for j in columns)
    minor = fmpq_mat([[coordinates[i, j] for j in columns] for i in rows])
    assert minor.det() != 0 and str(minor.det()) == relations['minor_determinant']
    weights = [Fraction(value) for value in relations['cartan_functional']]
    assert len(weights) == len(columns)
    assert all(sum(Fraction(str(coordinates[i, j])) * value for j, value in zip(columns, weights))
               == Fraction(str(scores[i, 0])) for i in range(56))
    homogeneous = fmpq_mat(relations['homogeneous_recipe_kernel'])
    assert homogeneous.nrows() == 56 - rank and homogeneous.ncols() == 56
    assert homogeneous.rank() == 56 - rank
    assert homogeneous * coordinates == fmpq_mat(56 - rank, len(basis))
    assert homogeneous * scores == fmpq_mat(56 - rank, 1)
    ordered_functional = [sum(Fraction(str(change[i, j])) * value for j, value in zip(columns, weights))
                          for i in range(len(basis))]
    assert list(map(str, ordered_functional)) == relations['ordered_functional']
    functional = Counter({decode_first(word): Fraction(value) for word, value in packet['dual']['scores']})
    for word, (index, sign) in ordered_section_words(basis, [i for i, value in enumerate(ordered_functional) if value]).items():
        functional[word] -= sign * ordered_functional[index]
    functional = {word: value for word, value in functional.items() if value}
    return functional, {'complete_relation_rows': 56, 'complete_relation_entries': entries,
                        'complete_Cartan_entries': cartan_entries, 'relation_coordinate_rank': rank,
                        'complete_homogeneous_recipe_dimension': 56 - rank,
                        'original_log_relation_sha256': digest.hexdigest(),
                        'corrected_dual_support': len(functional)}


def direct_contraction_rows(power, colours, basis, frame, functional):
    from orthogonal_glueball_adjoint_replay import parents
    from rank_four_lowered_replay import Q1d_multi
    ordered = ordered_section_words(basis, frame)
    all_parents = parents(set(ordered) | set(functional))
    positions = {basis[index]: i for i, index in enumerate(frame)}
    result = defaultdict(Counter)
    nonzero, negative = 0, 0
    for index, parent in enumerate(all_parents):
        values = Counter()
        for word, coefficient in Q1d_multi(parent, colours, 'SO_odd').items():
            sign, section = commuting_section(word)
            if sign and section in positions:
                values[positions[section]] += coefficient * sign
            sign, target = canonical(word)
            if sign:
                values[len(frame)] -= coefficient * sign * functional.get(target, 0)
        values = {i: value for i, value in values.items() if value}
        if values:
            nonzero += 1
            representative, sign = independent_orbit(parent, power)
            if not sign:
                negative += 1
            else:
                for i, value in values.items():
                    result[representative][i] += sign * value
        if (index + 1) % 4000 == 0:
            log('independent_all_direct_quantum_parents', done=index + 1, total=len(all_parents))
    result = {word: {i: value for i, value in row.items() if value}
              for word, row in result.items() if any(row.values())}
    return result, {'complete_direct_parent_count': len(all_parents),
                    'complete_parent_sha256': sha256(compact(all_parents)).hexdigest(),
                    'nonzero_query_parents': nonzero,
                    'negative_stabilizer_nonzero_query_parents': negative}


def verify_source_action(packet, basis, frame, kernel, functional):
    from orthogonal_glueball_first_pair import PfaffianCoefficient
    power, colours = packet['power'], packet['colours']
    rows, counts = direct_contraction_rows(power, colours, basis, frame, functional)
    action = packet['source_action']
    assert counts['complete_direct_parent_count'] == action['complete_parent_count']
    assert counts['complete_parent_sha256'] == action['complete_parent_sha256']
    assert len(rows) == action['source_orbit_count']
    weight_digest = sha256(compact([[word, [[i, str(value)] for i, value in sorted(row.items())]]
                                    for word, row in sorted(rows.items())])).hexdigest()
    assert weight_digest == action['all_weights_sha256']
    exported = {native_word(row['parent']): row for row in action['contraction_rows']}
    assert len(exported) == len(action['contraction_rows']) and set(exported) == set(rows)
    relation = IndependentDressedRelation(power, {'pattern': (), 'indices': (),
                                                 'plus': (0, 1, 2), 'minus': (0, 1, 2)})
    relation.project = PfaffianCoefficient(3, power - 6)
    relation.pf_degree = power + 9
    totals, coefficient_records = Counter(), []
    inverse_entries = nonzero = 0
    for index, (parent, row) in enumerate(sorted(rows.items())):
        inverse = inverse_natural_by_position_table(parent)
        value = sum(coefficient * relation.coefficient(encode_first(word))
                    for word, coefficient in inverse.items())
        assert value == Fraction(exported[parent]['source_coefficient']), ('original_source', parent, value)
        assert [[i, str(c)] for i, c in sorted(row.items())] == exported[parent]['weights']
        coefficient_records.append([parent, str(value)])
        inverse_entries += len(inverse)
        nonzero += bool(value)
        for i, coefficient in row.items():
            totals[i] += coefficient * value
        if (index + 1) % 160 == 0:
            log('independent_original_source_coefficients', done=index + 1, total=len(rows))
    relation.clear()
    digest = sha256(compact(coefficient_records)).hexdigest()
    assert digest == action['source_coefficients_sha256']
    assert [str(totals[i]) for i in range(len(frame))] == action['reconstruction']['restricted_action']
    full = kernel * fmpq_mat([[str(totals[i])] for i in range(len(frame))])
    assert [str(full[i, 0]) for i in range(len(basis))] == action['complete_first_trace']
    assert str(totals[len(frame)]) == action['canonical_third_coordinate'] == packet['canonical_third_coordinate']
    assert totals[len(frame)]
    assert action['source_scalar_determinant_degree'] == 3
    assert action['source_dotted_determinant_degree'] == power - 3
    assert action['quantum_orbit_remaining_dotted_character'] == power - 2
    assert action['largest_active_source_core_length'] <= action['proved_uniform_active_source_core_bound'] == 23
    counts.update({'source_orbits': len(rows), 'complete_inverse_entries': inverse_entries,
                   'nonzero_source_coefficients': nonzero, 'complete_first_coordinates': len(basis),
                   'canonical_third_coordinate': str(totals[len(frame)]),
                   'all_weights_sha256': weight_digest, 'source_coefficients_sha256': digest})
    return counts


def verify_first_correction(packet, relations):
    correction = packet['first_correction']
    first = fmpq_mat([packet['source_action']['complete_first_trace']])
    cartan = first * fmpq_mat(relations['cartan_change'])
    assert correction['complete_first_trace'] == packet['source_action']['complete_first_trace']
    assert [str(cartan[0, j]) for j in range(cartan.ncols())] == correction['complete_first_cartan']
    rows = fmpq_mat([row['cartan'] for row in relations['rows']])
    selected = correction['selected_rows']
    assert selected == relations['selected_rows']
    coefficients = [Fraction(value) for value in correction['coefficients']]
    assert len(coefficients) == len(selected)
    assert all(sum(value * Fraction(str(rows[i, j])) for i, value in zip(selected, coefficients))
               == Fraction(str(cartan[0, j])) for j in range(cartan.ncols()))
    score = sum(value * Fraction(relations['rows'][i]['second_score']) for i, value in zip(selected, coefficients))
    assert str(score) == correction['finite_correction_pairing'] == packet['canonical_finite_correction']
    assert Fraction(packet['canonical_raw_third_pairing']) + score == Fraction(packet['canonical_third_coordinate'])
    return {'complete_first_correction_coordinates': cartan.ncols(),
            'finite_correction_pairing': str(score), 'all_homogeneous_directions_checked': True}


def verify_projection_terminal(packet):
    from fortuity.full.letters import Q_letter
    from orthogonal_glueball_first_pair import PHI, GHOSTS
    from orthogonal_glueball_second_pair import tree_split
    power = packet['power']
    projection = packet['whole_chain_and_dual_projection']
    for kind, size, degrees in (('flavour', 3, (0, 3, 6, 9)),
                                ('dotted', 2, tuple(2 * (power - 3 + i) for i in range(4)))):
        rows = []
        for degree in degrees:
            for shape in product(range(degree + 1), repeat=size):
                if sum(shape) != degree or any(a < b for a, b in zip(shape, shape[1:])):
                    continue
                value = size * sum(n * (n + size - 1 - 2 * i) for i, n in enumerate(shape)) - degree ** 2
                rows.append((degree, shape, value))
        expected = {(degree, shape): value for degree, shape, value in rows}
        block = projection['complete_partition_inventory'][kind]
        actual = {(row['degree'], tuple(row['partition'])): row['casimir_eigenvalue'] for row in block['all_partitions']}
        assert len(actual) == len(block['all_partitions']) and actual == expected
        positive = sorted({value for value in expected.values() if value})
        assert block['nonzero_eigenvalues'] == positive
        assert block['factor_recipe'] == [['identity_minus_casimir_divided_by', value] for value in positive]
        for row in block['all_partitions']:
            value = prod(1 - Fraction(row['casimir_eigenvalue'], n) for n in positive)
            assert str(value) == row['projector_eigenvalue']
            assert value == int(row['casimir_eigenvalue'] == 0)
    assert len(projection['chain_operator_DAG']) == 4
    for order, row in enumerate(projection['chain_operator_DAG']):
        assert row['coefficient_order'] == order
        assert row['native_charges'] == [power - 3 + order, power - 3 + order, 3 - order, 3 - order, 3 - order]
        assert row['length'] == 2 * power + 2 - order
    checks = []
    letters = GHOSTS + PHI
    for i, left in enumerate(letters):
        assert not Q_letter(left)
        for j in range(i, len(letters)):
            right = letters[j]
            if left == right and parity(left) == 0:
                continue
            merged = (left[0] + right[0], left[1] + right[1], tuple(sorted(left[2] + right[2])))
            actual = {(a, b): coefficient for coefficient, a, b in Q_letter(merged)}
            if left == right:
                assert actual == {(left, right): 1}
            else:
                assert set(actual) == {(left, right), (right, left)}
                assert abs(actual[left, right]) == 1
                assert actual[left, right] == -(-1) ** (parity(left) * parity(right)) * actual[right, left]
            checks.append([i, j])
    assert len(checks) == 12 and checks == packet['terminal']['native_second_jet_pair_checks']
    original_phase, target = canonical((GHOSTS,) * power)
    primitive, section = tree_split(target)
    assert not primitive and section == {target: 1}
    assert native_word(packet['target_canonical_word']) == target
    assert original_phase == packet['target_canonical_phase'] == (-1) ** power
    original = original_phase * Fraction(packet['canonical_third_coordinate'])
    assert original == Fraction(packet['third_differential_in_original_S_convention']) and original
    assert packet['terminal']['power'] == power
    return {'native_second_jet_pairs': len(checks), 'whole_chain_projector_spectrum_complete': True,
            'terminal_universal_word_identity_checked_at_generators': True,
            'original_trace_target_phase': original_phase,
            'third_differential_in_original_S_convention': str(original)}


def verify(work):
    work = Path(work)
    started, cpu = time.monotonic(), time.process_time()
    authenticated = authenticate_inputs()
    packet = json.loads((work / 'certificate.json').read_text())
    source_bytes, relation_bytes = (work / 'source.json').read_bytes(), (work / 'relations.json').read_bytes()
    assert sha256(source_bytes).hexdigest() == packet['source_sha256']
    assert sha256(relation_bytes).hexdigest() == packet['relations_sha256']
    source, relations = json.loads(source_bytes), json.loads(relation_bytes)
    power, colours = packet['power'], packet['colours']
    assert power >= 6 and colours == power + 5 and packet['level'] == 6 * power
    assert packet['group'] == 'SO(' + str(colours) + ')'
    assert packet['chain']['coefficient_oracle_sha256'] == sha256((HERE / 'oracle.py').read_bytes()).hexdigest()
    stages = []

    def stage(name, function):
        before, before_cpu = time.monotonic(), time.process_time()
        value = function()
        stages.append({'stage': name, 'wall_seconds': time.monotonic() - before,
                       'cpu_seconds': time.process_time() - before_cpu})
        log('independent_stage_complete', completed_stage=name,
            wall_seconds=stages[-1]['wall_seconds'], cpu_seconds=stages[-1]['cpu_seconds'])
        return value

    backend = stage('compile_original_log_backend', lambda: compile_backend(work / 'independent-backend'))
    from raw_catalog_bound import verify as verify_raw_bound
    raw_bound = stage('independent_raw_integer_bound', verify_raw_bound)
    from oracle import verify_projector_transposes
    oracle_controls = stage('complete_projector_transpose_controls', verify_projector_transposes)
    scalar = stage('independent_complete_scalar_source', lambda: verify_scalar_source(source, power, colours))
    inverse_controls = stage('complete_position_table_controls', validate_inverse_controls)
    basis, frame, kernel = stage('independent_complete_invariant_frame',
                                lambda: verify_raising_frame(packet['source_action']['reconstruction']))
    adjoints = stage('independent_every_adjoint_column', lambda: verify_adjoints(packet))
    functional, finite = stage('independent_original_full_finite_relations',
                               lambda: verify_relations(packet, relations, basis))
    action = stage('independent_all_source_contractions',
                   lambda: verify_source_action(packet, basis, frame, kernel, functional))
    correction = stage('independent_full_first_continuation', lambda: verify_first_correction(packet, relations))
    terminal = stage('independent_projection_and_universal_terminal', lambda: verify_projection_terminal(packet))
    assert STATS['maximum_raw_word_length'] <= 23
    assert STATS['cache_peak_polynomial_states'] <= 100000
    result = {'passed': True, 'power': power, 'colours': colours, 'level': 6 * power,
              'certificate_sha256': sha256((work / 'certificate.json').read_bytes()).hexdigest(),
              'source_sha256': sha256(source_bytes).hexdigest(), 'relations_sha256': sha256(relation_bytes).hexdigest(),
              'authenticated_inputs': authenticated,
              'loaded_mathematical_sources': loaded_sources(),
              'independent_backend': backend, 'independent_backend_stats': STATS,
              'independent_raw_integer_bound': raw_bound,
              'complete_executable_projector_transpose_controls': oracle_controls,
              'independent_scalar_source': scalar, 'complete_position_table_controls': inverse_controls,
              'independent_complete_adjoints': adjoints, 'independent_complete_finite_relations': finite,
              'independent_complete_source_action': action, 'independent_complete_first_correction': correction,
              'independent_projection_terminal': terminal,
              'complete_source_and_correction': True,
              'complete_lower_page_target_checks': True,
              'all_homogeneous_freedom_retained': True,
              'native_normalization_unchanged': True,
              'complete_reflection_even_sector': True,
              'SFT_straightening_proof_sha256': sha256((HERE / 'SFT_STRAIGHTENING.md').read_bytes()).hexdigest(),
              'scope': 'Complete registered page-three task, using the proven full SFT quotient and universal homotopy identities. Not a census of all source classes.',
              'stages': stages, 'wall_seconds': time.monotonic() - started,
              'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'answer_artifacts_read': False,
              'verifier_sha256': sha256(Path(__file__).read_bytes()).hexdigest()}
    (work / 'independent-verification.json').write_bytes(compact(result))
    log('independent_complete_passed', power=power, colours=colours,
        third_differential=terminal['third_differential_in_original_S_convention'])
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions are mandatory.')
    verify(args.work)
