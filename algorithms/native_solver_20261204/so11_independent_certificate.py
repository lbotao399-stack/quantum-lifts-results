#!/usr/bin/env python3
"""Independent decisive replay of the complete natural-source SO(11) packet.

The forward reversal schedule is inverted as an abstract permutation of
labelled positions.  It does not call the production inverse homotopy,
cyclic Pfaffian transfer, symmetry-frame builder or orbit-action shortcut.
Native Q1, the original Pfaffian formula and character arithmetic are pinned
mathematical inputs; all emitted numerical certificates are reconstructed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path
import argparse
import json
import time

from so11_independent_algebra import (
    canonical, trace_canonical, parity, differential, independent_orbit,
)


def compact(data):
    return json.dumps(data, sort_keys=True, separators=(',', ':')).encode() + b'\n'


def native_word(value):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in value)


def monomial(value):
    return tuple(tuple(trace) for trace in value)


def log(stage, **data):
    print(json.dumps(dict(stage=stage, **data), sort_keys=True), flush=True)


@lru_cache(None)
def bubble_schedule(length):
    """Every state immediately BEFORE a swap in literal forward reversal."""
    order = list(range(length))
    records = []
    for end in range(length - 1, 0, -1):
        for position in range(end):
            records.append((tuple(order), position))
            order[position], order[position + 1] = order[position + 1], order[position]
    assert order == list(range(length - 1, -1, -1))
    return tuple(records)


@lru_cache(100000)
def inverse_trace_by_position_table(trace):
    """Reconstruct original labelled positions for each possible forward term.

    Distinct target presentations are enough. A raw source presentation is
    counted once for each forward swap; the multiplicity of its dihedral
    stabilizer changes 1/(2L) into 1/|orbit|. This table construction has no
    production middle/tail decomposition or inverse sign formula.
    """
    from fortuity.full.letters import Q_letter
    length = len(trace) + 1
    if length % 2 == 0:
        return ()
    answer = Counter()
    orientations = {order[cut:] + order[:cut]
                    for order in (trace, trace[::-1]) for cut in range(len(trace))}
    for target in orientations:
        places = [i for i, (a, b, theta) in enumerate(target) if a + b + len(theta) == 2]
        if len(places) != 1:
            continue
        place = places[0]
        split = Counter()
        for coefficient, left, right in Q_letter(target[place]):
            split[left, right] += coefficient
        for order, position in bubble_schedule(length):
            if position != place:
                continue
            for (left, right), native_coefficient in split.items():
                if not native_coefficient:
                    continue
                assignment = target[:place] + (left, right) + target[place + 1:]
                original = [None] * length
                for label, letter in zip(order, assignment):
                    original[label] = letter
                original = tuple(original)
                orientation, normalized = trace_canonical(original)
                if not orientation:
                    continue
                odd_positions = [label for label in order if parity(original[label])]
                permutation_sign = (-1) ** sum(a > b for i, a in enumerate(odd_positions)
                                               for b in odd_positions[i + 1:])
                prefix_sign = (-1) ** sum(map(parity, assignment[:place]))
                commutator_coefficient = 2 if left == right and parity(left) else 1
                factor = Fraction(commutator_coefficient, native_coefficient)
                source_orbit = {order[cut:] + order[:cut]
                                for order in (original, original[::-1]) for cut in range(length)}
                answer[original, target] += factor * Fraction(permutation_sign * prefix_sign,
                                                              2 * len(source_orbit))
    return tuple((source, target, coefficient) for (source, target), coefficient in answer.items()
                 if coefficient)


@lru_cache(100000)
def inverse_natural_by_position_table(parent):
    locations = [(i, j) for i, trace in enumerate(parent) for j, (a, b, theta) in enumerate(trace)
                 if a + b + len(theta) == 2]
    if len(locations) != 1 or any(a + b + len(theta) > 2
                                  for trace in parent for a, b, theta in trace):
        return {}
    active = locations[0][0]
    if len(parent[active]) % 2:
        return {}
    spectators = parent[:active] + parent[active + 1:]
    odd_trace_count = 1 + sum(len(trace) % 2 for trace in spectators)
    prefix = (-1) ** sum(parity(letter) for trace in spectators for letter in trace)
    answer = Counter()
    for original, target, value in inverse_trace_by_position_table(parent[active]):
        source_sign, source = canonical(spectators + (original,))
        target_sign, normalized_target = canonical(spectators + (target,))
        if not source_sign or not target_sign:
            continue
        assert normalized_target == parent
        _, normalized_trace = trace_canonical(original)
        # The forward Leibniz sum runs over positions, including equal even
        # factors. The single merged parent represents all these choices.
        multiplicity = source.count(normalized_trace)
        answer[source] += value * Fraction(prefix * source_sign * target_sign * multiplicity,
                                           odd_trace_count)
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def commuting_normalize(traces):
    odd = [trace for trace in traces if (trace[0] + trace[1]) % 2]
    if len(odd) != len(set(odd)):
        return 0, ()
    key = lambda trace: (sum(trace), trace)
    sign = (-1) ** sum(key(a) > key(b) for i, a in enumerate(odd) for b in odd[i + 1:])
    return sign, tuple(sorted(traces, key=key))


def commuting_section(word):
    traces, sign = [], 1
    for trace in word:
        if len(trace) % 2:
            return 0, ()
        weight = [0] * 5
        ghost_order = []
        for a, b, theta in trace:
            assert a + b + len(theta) == 1
            if theta:
                weight[theta[0] + 2] += 1
            else:
                ghost_order.append(0 if a else 1)
                weight[0] += a
                weight[1] += b
        if len(set(ghost_order)) != len(ghost_order):
            return 0, ()
        sign *= (-1) ** sum(a > b for i, a in enumerate(ghost_order) for b in ghost_order[i + 1:])
        traces.append(tuple(weight))
    orientation, normalized = commuting_normalize(traces)
    return sign * orientation, normalized


@lru_cache(None)
def commuting_basis(weight):
    """Independent bounded-occupation generation of every trace monomial."""
    if min(weight) < 0:
        return ()
    types = [trace for trace in product(*(range(min(n, 1) + 1) if i < 2 else range(n + 1)
                                        for i, n in enumerate(weight)))
             if sum(trace) > 0 and sum(trace) % 2 == 0]
    types.sort(key=lambda trace: (sum(trace), trace))
    answers = []

    def visit(position, remaining, chosen):
        if not any(remaining):
            answers.append(chosen)
            return
        if position == len(types):
            return
        trace = types[position]
        limit = min((a // b for a, b in zip(remaining, trace) if b), default=0)
        if (trace[0] + trace[1]) % 2:
            limit = min(limit, 1)
        for count in range(limit + 1):
            visit(position + 1, tuple(a - count * b for a, b in zip(remaining, trace)),
                  chosen + (trace,) * count)

    visit(0, tuple(weight), ())
    # The packet's order is checked as a set, and its coordinate order is
    # subsequently used only after full independent membership validation.
    return tuple(answers)


def verify_raising_frame(record):
    from flint import fmpq_mat
    weight = tuple(record['weight'])
    basis = tuple(map(monomial, record['basis']))
    assert len(basis) == len(set(basis)) and set(basis) == set(commuting_basis(weight))
    all_rows = []
    assert [(r['source_slot'], r['target_slot']) for r in record['raising_blocks']] == [(1, 0), (3, 2), (4, 3)]
    for block in record['raising_blocks']:
        source, target = block['source_slot'], block['target_slot']
        shifted = list(weight)
        shifted[source] -= 1
        shifted[target] += 1
        target_basis = tuple(map(monomial, block['basis']))
        assert shifted == block['weight']
        assert len(target_basis) == len(set(target_basis))
        assert set(target_basis) == set(commuting_basis(tuple(shifted)))
        index = {word: i for i, word in enumerate(target_basis)}
        matrix = [[0] * len(basis) for word in target_basis]
        for column, word in enumerate(basis):
            for position, trace in enumerate(word):
                if trace[source] == 0 or (target < 2 and trace[target]):
                    continue
                changed = list(trace)
                changed[source] -= 1
                changed[target] += 1
                sign, value = commuting_normalize(word[:position] + (tuple(changed),) + word[position + 1:])
                if sign:
                    matrix[index[value]][column] += sign * trace[source]
        assert matrix == block['matrix']
        all_rows.extend(matrix)
    matrix = fmpq_mat(all_rows)
    kernel = fmpq_mat(record['kernel'])
    frame = record['coordinate_frame']
    assert kernel.nrows() == len(basis) and kernel.ncols() == len(frame)
    assert len(frame) == len(set(frame)) and all(0 <= i < len(basis) for i in frame)
    assert matrix.rank() + len(frame) == len(basis)
    assert matrix * kernel == fmpq_mat(matrix.nrows(), len(frame))
    assert all(kernel[i, j] == int(k == j) for k, i in enumerate(frame) for j in range(len(frame)))
    return basis, frame, kernel


def validate_inverse_controls():
    """Complete small banks, rather than a selection of forward supports."""
    from so11_algebra import natural_primitive
    alphabet = ((0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)), (1, 0, ()), (0, 1, ()))
    traces = sorted({value[0] for letters in product(alphabet, repeat=3)
                     for sign, value in [canonical((letters,))] if sign})
    checked = 0
    for count in (2, 3):
        sources = sorted({word for raw in combinations_with_replacement(traces, count)
                          for sign, word in [canonical(raw)] if sign})
        transpose = defaultdict(dict)
        for word in sources:
            for parent, value in natural_primitive(word).items():
                transpose[parent][word] = value
        for parent, expected in transpose.items():
            actual = inverse_natural_by_position_table(parent)
            assert actual == expected, (parent, actual, expected)
            checked += 1
    return checked


FIRST_LETTERS = ((0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)), (1, 0, ()), (0, 1, ()))


def encode_first(word):
    return tuple(tuple(FIRST_LETTERS.index(letter) for letter in trace) for trace in word)


def decode_first(word):
    return tuple(tuple(FIRST_LETTERS[index] for index in trace) for trace in word)


@lru_cache(10000)
def unique_orders(letters):
    counts = Counter(letters)
    choices = sorted(counts)
    answer = []

    def extend(prefix):
        if len(prefix) == len(letters):
            answer.append(prefix)
            return
        for letter in choices:
            if counts[letter]:
                counts[letter] -= 1
                extend(prefix + (letter,))
                counts[letter] += 1

    extend(())
    return tuple(answer)


def ordered_section_words(basis, indices):
    answer = {}
    letters = FIRST_LETTERS[3:] + FIRST_LETTERS[:3]
    for index in indices:
        word = basis[index]
        choices = [unique_orders(tuple(letter for letter, count in zip(letters, trace)
                                       for _ in range(count))) for trace in word]
        for raw in product(*choices):
            sign, target = canonical(raw)
            if sign:
                section_sign, section = commuting_section(target)
                assert section_sign and section == word
                answer[target] = index, section_sign
    return answer


def tree_input_columns(support):
    from fortuity.full.letters import Q_letter
    answer = set()
    for word in support:
        for index, trace in enumerate(word):
            for place in range(len(trace)):
                rotated = trace[place:] + trace[:place]
                left, right = rotated[:2]
                if set(left[2]) & set(right[2]):
                    continue
                jet = left[0] + right[0], left[1] + right[1], tuple(sorted(left[2] + right[2]))
                if not any((a, b) == (left, right) for _, a, b in Q_letter(jet)):
                    continue
                sign, source = canonical(word[:index] + ((jet,) + rotated[2:],) + word[index + 1:])
                if sign:
                    answer.add(source)
    return answer


def verify_adjoints(packet):
    from fortuity.full.letters import Q_letter
    from orthogonal_glueball_second_pair import first_score, predecessors
    from orthogonal_glueball_adjoint_replay import parents
    from rank_four_lowered_replay import Q1d_multi
    orientation, pure = canonical((FIRST_LETTERS[3:],) * 6)
    assert orientation == 1
    _, pure_section = commuting_section(pure)
    first = {word: Fraction(first_score(11, word)) for word in predecessors([pure])
             if first_score(11, word)}
    second = {decode_first(word): Fraction(value) for word, value in packet['dual']['scores']}
    records = []
    for order, current, lower in ((1, first, {pure: 1}), (2, second, first)):
        columns = sorted(tree_input_columns(current) | set(parents(lower, active_even=False)))
        digest = sha256()
        for word in columns:
            classical = sum(value * current.get(target, 0)
                            for target, value in differential({word: 1}, Q_letter).items())
            quantum = Fraction()
            for raw, value in Q1d_multi(word, 11, 'SO_odd').items():
                if order == 1:
                    sign, target = commuting_section(raw)
                    if target == pure_section:
                        quantum += sign * value
                else:
                    sign, target = canonical(raw)
                    quantum -= sign * value * first.get(target, 0)
            assert classical == quantum
            digest.update(compact([word, str(classical), str(quantum)]))
        actual = {'order': order, 'complete_column_count': len(columns),
                  'all_column_identity_sha256': digest.hexdigest()}
        assert actual == packet['adjoint_checks'][order - 1]
        records.append(actual)
    return records


def corrected_dual(case, lower, basis):
    """Re-solve the small exact quotient dual and every relation equation."""
    from flint import fmpq_mat
    from orthogonal_glueball_cartan_basis import matrix
    coordinates = fmpq_mat([row['cartan'] for row in case['rows']])
    scores = fmpq_mat([[row['second_score']] for row in case['rows']])
    columns = lower['site_functional']['columns']
    weights = [Fraction(value) for value in lower['site_functional']['weights']]
    assert coordinates.rank() == len(columns)
    assert all(sum(Fraction(str(coordinates[i, j])) * value for j, value in zip(columns, weights))
               == Fraction(str(scores[i, 0])) for i in range(coordinates.nrows()))
    transform = matrix(6)
    assert transform.nrows() == transform.ncols() == len(basis)
    assert transform.det() != 0
    row = [sum(Fraction(str(transform[i, j])) * value for j, value in zip(columns, weights))
           for i in range(len(basis))]
    answer = Counter({decode_first(word): Fraction(value) for word, value in case['dual']['scores']})
    for word, (i, sign) in ordered_section_words(basis, [i for i, value in enumerate(row) if value]).items():
        answer[word] -= sign * row[i]
    return {word: value for word, value in answer.items() if value}


def verify_correction_relations(case, basis):
    from orthogonal_glueball_second_sources import Relation, specs
    specifications = []
    for spec in specs(6):
        relation = Relation(6, spec)
        if relation.pf_degree > 11:
            specifications.append(spec)
        relation.clear()
    assert len(specifications) == len(case['rows'])
    entries = 0
    for index, (spec, record) in enumerate(zip(specifications, case['rows'])):
        assert json.loads(json.dumps(spec)) == record['spec']
        relation = Relation(6, spec)
        assert relation.pf_degree == record['pfaffian_degree'] > 11
        values = [relation.cartan(word) for word in basis]
        assert [str(value) for value in values] == record['cartan']
        score = sum(Fraction(value) * relation.coefficient(monomial(word))
                    for word, value in case['dual']['scores'])
        assert score == Fraction(record['second_score'])
        entries += len(values) + len(case['dual']['scores'])
        relation.clear()
        if (index + 1) % 8 == 0:
            log('independent_original_correction_relations', done=index + 1, total=len(specifications))
    return entries


def verify_lower_relations(lower, functional):
    from flint import fmpq_mat
    from orthogonal_glueball_relation_span import determinant, relation_dimension
    assert [relation_dimension(11, 6, grade, False) for grade in (0, 1)] == lower['lower_full_weight_relations'] == [0, 0]
    dimension = relation_dimension(11, 6, 2)
    assert dimension == lower['grade_two_flavour_singlet_relations'] == lower['rank']
    assert len(lower['independent']) == dimension and not lower['nonzero_residuals']
    probes = tuple(map(monomial, lower['probes']))
    rows = []
    for index, record in enumerate(lower['independent']):
        relation = determinant(6, record['spec'])
        assert relation.pf_degree > 11
        values = [relation.coefficient(word) for word in probes]
        assert [str(value) for value in values] == record['probe_values']
        score = sum(value * relation.coefficient(encode_first(word)) for word, value in functional.items())
        assert score == 0 == Fraction(record['residual'])
        rows.append(list(map(str, values)))
        relation.clear()
        if (index + 1) % 8 == 0:
            log('independent_original_lower_relations', done=index + 1, total=dimension)
    assert fmpq_mat(rows).rank() == dimension
    columns = lower['minor_columns']
    assert len(columns) == len(set(columns)) == dimension
    minor = fmpq_mat([[row[j] for j in columns] for row in rows])
    assert str(minor.det()) == lower['minor_determinant'] and minor.det() != 0
    return dimension * (len(probes) + len(functional))


def direct_contraction_rows(basis, frame, functional):
    from orthogonal_glueball_adjoint_replay import parents
    from rank_four_lowered_replay import Q1d_multi
    ordered = ordered_section_words(basis, frame)
    all_parents = parents(set(ordered) | set(functional))
    positions = {basis[index]: k for k, index in enumerate(frame)}
    result = defaultdict(Counter)
    nonzero_parents, negative = 0, 0
    for index, parent in enumerate(all_parents):
        values = Counter()
        for word, coefficient in Q1d_multi(parent, 11, 'SO_odd').items():
            sign, section = commuting_section(word)
            if sign and section in positions:
                values[positions[section]] += coefficient * sign
            sign, target = canonical(word)
            if sign:
                values[len(frame)] -= coefficient * sign * functional.get(target, 0)
        values = {i: value for i, value in values.items() if value}
        if values:
            nonzero_parents += 1
            representative, sign = independent_orbit(parent)
            if not sign:
                negative += 1
            else:
                for i, value in values.items():
                    result[representative][i] += sign * value
        if (index + 1) % 4000 == 0:
            log('independent_all_direct_quantum_parents', done=index + 1, total=len(all_parents))
    result = {word: {i: value for i, value in row.items() if value}
              for word, row in result.items() if any(row.values())}
    return result, {'all_direct_quantum_parents': len(all_parents),
                    'nonzero_query_parents': nonzero_parents,
                    'negative_stabilizer_nonzero_query_parents': negative}


def verify_source_contraction(packet, basis, frame, kernel, functional):
    from flint import fmpq_mat
    from orthogonal_glueball_adjoint_replay import source_relation
    rows, counts = direct_contraction_rows(basis, frame, functional)
    contraction = packet['contractions']
    assert len(rows) == contraction['source_orbits']
    assert counts['all_direct_quantum_parents'] == contraction['complete_parents']
    weight_digest = sha256(compact([[word, [[i, str(value)] for i, value in sorted(row.items())]]
                                    for word, row in sorted(rows.items())])).hexdigest()
    assert weight_digest == contraction['all_orbit_weights_sha256']
    exported = {native_word(record['parent']): record for record in contraction['contraction_rows']}
    assert set(exported) == set(rows) and len(exported) == len(contraction['contraction_rows'])
    relation = source_relation()
    totals, source_records = Counter(), []
    nonzero_sources = 0
    inverse_entries = 0
    for index, (parent, row) in enumerate(sorted(rows.items())):
        inverse = inverse_natural_by_position_table(parent)
        value = sum(coefficient * relation.coefficient(encode_first(word))
                    for word, coefficient in inverse.items())
        assert value == Fraction(exported[parent]['source_coefficient'])
        assert [[i, str(c)] for i, c in sorted(row.items())] == exported[parent]['weights']
        source_records.append([parent, str(value)])
        inverse_entries += len(inverse)
        nonzero_sources += bool(value)
        for i, coefficient in row.items():
            totals[i] += coefficient * value
        if (index + 1) % 160 == 0:
            log('independent_original_source_coefficients', done=index + 1, total=len(rows))
    relation.clear()
    assert sha256(compact(source_records)).hexdigest() == contraction['source_coefficients_sha256']
    restricted = fmpq_mat([[str(totals[i])] for i in range(len(frame))])
    assert [str(totals[i]) for i in range(len(frame))] == contraction['reconstruction']['restricted_action']
    full = kernel * restricted
    assert [str(full[i, 0]) for i in range(len(basis))] == contraction['first_trace']
    assert str(totals[len(frame)]) == contraction['third_coordinate'] and totals[len(frame)] != 0
    counts.update(source_orbits=len(rows), independent_inverse_entries=inverse_entries,
                  nonzero_source_coefficients=nonzero_sources,
                  complete_first_coordinates=len(basis), third_coordinate=str(totals[len(frame)]),
                  source_coefficients_sha256=sha256(compact(source_records)).hexdigest(),
                  all_orbit_weights_sha256=weight_digest)
    return counts


def verify_first_correction(packet, case):
    from flint import fmpq_mat
    from orthogonal_glueball_cartan_basis import matrix
    first = fmpq_mat([packet['contractions']['first_trace']]) * matrix(6)
    assert [str(first[0, i]) for i in range(first.ncols())] == packet['first_correction']['all_first_Cartan_coordinates']
    rows = fmpq_mat([record['cartan'] for record in case['rows']])
    coefficients = {int(i): Fraction(value) for i, value in packet['first_correction']['correction_coefficients'].items()}
    assert all(sum(value * Fraction(str(rows[i, j])) for i, value in coefficients.items())
               == Fraction(str(first[0, j])) for j in range(rows.ncols()))
    selected = packet['first_correction']['selected_relation_rows']
    columns = packet['first_correction']['minor_columns']
    assert rows.rank() == len(selected) == len(columns)
    minor = fmpq_mat([[rows[i, j] for j in columns] for i in selected])
    assert str(minor.det()) == packet['first_correction']['independence_minor'] and minor.det() != 0
    return rows.ncols()


def pure_ghost_basis():
    """All length-twelve canonical pure-ghost multitraces, independently."""
    plus, minus = FIRST_LETTERS[3:]
    traces = set()
    for length in range(2, 13):
        for trace in product((plus, minus), repeat=length):
            if trace.count(plus) > 6 or trace.count(minus) > 6:
                continue
            sign, word = canonical((trace,))
            if sign:
                traces.add(word[0])
    choices = sorted(traces)
    answer = set()

    def visit(start, p, m, prefix):
        if p == m == 0:
            sign, word = canonical(prefix)
            if sign:
                answer.add(word)
            return
        for i in range(start, len(choices)):
            trace = choices[i]
            a, b = trace.count(plus), trace.count(minus)
            if a <= p and b <= m:
                visit(i + len(trace) % 2, p - a, m - b, prefix + (trace,))

    visit(0, 6, 6, ())
    return answer


def verify_terminal(record):
    from fortuity.full.letters import Q_letter
    symbols = dict(zip('ABC+-', FIRST_LETTERS))
    symbols.update({'u': (0, 2, ()), 'v': (1, 1, ()), 'w': (2, 0, ())})
    decode = lambda word: tuple(tuple(symbols[letter] for letter in trace) for trace in word)
    columns = {decode(row['word']): row for row in record['columns']}
    assert len(columns) == len(record['columns']) and set(columns) == pure_ghost_basis()
    _, pure = canonical((FIRST_LETTERS[3:],) * 6)
    support, sections = set(), 0
    for word, row in columns.items():
        cochain = {decode(term): Fraction(value) for value, term in row['h']}
        assert all(canonical(term) == (1, term) for term in cochain)
        expected = Counter({word: 1})
        if row['section']:
            assert word == pure and row['section'] == 1
            expected[pure] -= 1
            sections += 1
        assert differential(cochain, Q_letter) == {word: value for word, value in expected.items() if value}
        support.update(cochain)
    assert sections == record['surviving_sections'] == 1
    assert len(support) == record['primitive_words']
    for word in support:
        assert sum(map(len, word)) == 11
        assert sum(a for trace in word for a, _, _ in trace) == 6
        assert sum(b for trace in word for _, b, _ in trace) == 6
        assert all(not theta for trace in word for _, _, theta in trace)
    return {'complete_terminal_words': len(columns), 'complete_terminal_primitive_words': len(support)}


def verify(certificate, output):
    started = time.monotonic_ns()
    certificate = Path(certificate)
    packet = json.loads(certificate.read_text())
    assert packet['task_id'] == 'SO11-j36-S6-d3' and packet['group'] == 'SO(11)'
    assert packet['source_definition']['type'] == 'tensor_natural_Pfaffian_primitive'
    assert packet['source_definition']['degree'] == 15
    assert packet['source_definition']['scalar_determinant_degree'] == 3
    assert packet['source_definition']['odd_markers'] == list(range(6))
    assert packet['source_definition']['double_ghost_tiles'] == 0
    assert packet['source_definition']['trace_log_normalization'] == '1/2 Tr log(1+A)'
    assert packet['source_definition']['reversal_primitive_normalization'] == '1/2'
    assert packet['source_definition']['native_Qr_normalization_changed'] is False
    siblings = {}
    for name, key in (('generated-correction-relations.json', 'correction_relations_sha256'),
                      ('generated-lower-relations.json', 'lower_relations_sha256')):
        data = (certificate.parent / name).read_bytes()
        assert sha256(data).hexdigest() == packet[key]
        siblings[name] = json.loads(data)
    case, lower = siblings['generated-correction-relations.json'], siblings['generated-lower-relations.json']
    assert case['dual'] == packet['dual']
    stages = []

    def stage(name, function):
        start = time.monotonic_ns()
        value = function()
        stages.append({'stage': name, 'wall_ns': time.monotonic_ns() - start})
        log('independent_stage_complete', name=name, wall_ns=stages[-1]['wall_ns'])
        return value

    inverse_controls = stage('complete_position_table_controls', validate_inverse_controls)
    basis, frame, kernel = stage('complete_independent_invariant_frame',
        lambda: verify_raising_frame(packet['contractions']['reconstruction']))
    adjoints = stage('all_independent_adjoint_columns', lambda: verify_adjoints(packet))
    functional = stage('independent_quotient_functional', lambda: corrected_dual(case, lower, basis))
    correction_entries = stage('all_original_Pfaffian_correction_entries',
        lambda: verify_correction_relations(case, basis))
    lower_entries = stage('all_original_Pfaffian_lower_relation_entries',
        lambda: verify_lower_relations(lower, functional))
    source = stage('all_independent_source_contractions',
        lambda: verify_source_contraction(packet, basis, frame, kernel, functional))
    first_coordinates = stage('all_first_correction_coordinates', lambda: verify_first_correction(packet, case))
    terminal = stage('complete_independent_terminal_homotopy', lambda: verify_terminal(packet['terminal']))
    result = {'status': 'passed', 'certificate_sha256': sha256(certificate.read_bytes()).hexdigest(),
              'independent_position_table_columns': inverse_controls,
              'independent_adjoint_checks': adjoints, 'original_correction_entries': correction_entries,
              'original_lower_relation_entries': lower_entries,
              'first_correction_coordinates': first_coordinates, **source, **terminal,
              'stages': stages, 'wall_ns': time.monotonic_ns() - started,
              'independence': 'Independent canonicalization, position-table transpose, direct all-parent contraction weights, complete commuting basis and raising equations, rational identities and terminal Q0 replay. Original Pfaffian DP replaces production cyclic transfer.',
              'shared_mathematical_inputs': 'Pinned native single-letter Q0, native Q1/Fierz kernel and its complete inverse-parent generator, original Pfaffian definition, Cartan-plane conversion and exact orthogonal character formula.',
              'scope': 'Complete natural-source fixed SO11 panel task; full homogeneous freedom is covered by all-column adjoint identities and the character-complete finite-relation descent. No physical energy or instanton conclusion.',
              'verifier_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'independent_algebra_sha256': sha256((Path(__file__).parent / 'so11_independent_algebra.py').read_bytes()).hexdigest()}
    Path(output).write_bytes(compact(result))
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--certificate', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions are required')
    from so11 import setup
    setup(args.sources)
    import mixed_incoming  # Initialize the pinned public runtime.
    verify(args.certificate, args.output)

