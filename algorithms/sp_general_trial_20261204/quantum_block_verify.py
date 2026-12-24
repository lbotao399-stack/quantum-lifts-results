"""Complete block certificates for the full quantum strip, without dense Q.

The checker imports no correction-family producer.  It rebuilds native
residuals, verifies every exact Q0 splitting and kernel certificate, checks
complete homogeneous bases, and proves each block-elimination dimension.
The independent literal Q0 and exact classical acceptance argument are
reused from classical_verify; positive native kernels remain shared input.
"""
from fractions import Fraction
from hashlib import sha256
import json
import time

from flint import nmod_mat

from classical_verify import (canonical_literal, check_cohomology, decode_rows,
                              q_literal, raising_literal, rank_lower)
from exact_linear import ExactSpan, add_scaled, apply, export_record, import_vectors, pairing
from native_space import BASE_PRIME, certify_zero, evaluate, key_of, native
from quantum_native import NativeQuantum, bare_order_bound, charges, correction_profile, shifted


def one(value):
    return import_vectors([value])[0]


def vector_span(vectors):
    result = ExactSpan()
    for index, vector in enumerate(vectors):
        result.append(vector, index)
    return result


def contained(span, vector):
    try:
        span.express(vector)
        return True
    except ValueError:
        return False


def kernel_certificate(columns, nrows, vectors, certificate):
    free = certificate['free']
    assert len(vectors) == len(free) and len(set(free)) == len(free)
    assert all(vector.get(index, 0) == int(i == j)
               for i, vector in enumerate(vectors) for j, index in enumerate(free))
    assert all(not apply(columns, vector) for vector in vectors)
    rank = rank_lower(columns, nrows)
    assert rank == certificate['rank'] == len(columns) - len(vectors)


class CompleteBlockChecker:
    def __init__(self, provider):
        self.provider = provider
        self.quantum = NativeQuantum(provider.rank, provider.workdir / 'independent-positive-kernels',
                                     kernel_source=provider.quantum.kernel_root)
        self.residual_columns = self.family_stages = 0
        self.classical_receipt = None

    def verify_classical_inputs(self):
        word_checks = frame_entries = literal_columns = 0
        for (weight, length), space in sorted(self.provider.spaces.items()):
            assert space.rank == self.provider.rank and space.weight == weight and space.length == length
            assert not space.full_weight_space
            generated, generation = native.highest_weights(weight, length)
            rows = [row for degree in sorted(generated) for row in generated[degree]]
            assert rows == space.rows and generation == space.generation
            assert len(rows) == space.formal_dimension
            assert len(space.projection) == len(rows)
            for row in rows:
                assert all(not raising_literal(row, operator) for operator in (1, 2, 3))
                for word in row:
                    assert canonical_literal(word) == (1, word)
                    word_checks += 1
            dimension = sum(native.dimensions(weight, length, space.rank).values())
            assert dimension == space.dimension == space.frame['dimension']
            assert len(space.finite_rows) == dimension
            assert space.finite_rows == [rows[index] for index in space.basis_indices]
            coverage = []
            for block in space.frame['blocks']:
                coverage.extend(block['source_indices'])
                expected = block['degree'], tuple(tuple(value) for value in block['skeleton'])
                assert all(key_of(word) == expected for index in block['source_indices'] for word in rows[index])
            assert sorted(coverage) == list(range(len(rows)))
            values = evaluate(rows, space.frame, BASE_PRIME, self.provider.workdir, controls=True)
            frame_entries += int(values.size)
            assert space.basis_indices == space.frame['minor_rows']
            if dimension:
                determinant = int(nmod_mat(values[space.basis_indices].tolist(), BASE_PRIME).det())
                assert determinant == space.frame['determinant'] and determinant
            free = space.relation_proof['independent_free_rows']
            assert len(space.relations) == len(rows) - dimension == len(free)
            assert all(vector.get(index, 0) == int(i == j)
                       for i, vector in enumerate(space.relations) for j, index in enumerate(free))
            relations = [native.combine(rows, vector) for vector in space.relations]
            assert certify_zero(relations, space.frame, self.provider.workdir)['passed']
            assert [space.projection[index] for index in space.basis_indices] == [
                {i: Fraction(1)} for i in range(dimension)]
            assert all(not apply(space.projection, vector) for vector in space.relations)
        for (weight, length), columns in sorted(self.provider.maps.items()):
            source = self.provider.spaces[(weight, length)]
            target = self.provider.spaces[(weight, length + 1)]
            formal = self.provider.formal_maps[(weight, length)]
            assert len(columns) == source.dimension
            assert len(formal) == len(source.rows) == source.formal_dimension
            for row, vector in zip(source.rows, formal):
                image = q_literal(row)
                assert not q_literal(image)
                assert native.combine(target.rows, vector) == image
                literal_columns += 1
            quotient = [apply(target.projection, vector) for vector in formal]
            assert all(apply(columns, source.projection[i]) == vector for i, vector in enumerate(quotient))
            assert all(not apply(quotient, relation) for relation in source.relations)
        for (weight, length), node in sorted(self.provider.nodes.items()):
            check_cohomology(export_record(node.formal_cohomology),
                self.provider.formal_maps[(weight, length - 1)], self.provider.formal_maps[(weight, length)],
                node.space.formal_dimension, node.after.formal_dimension)
            check_cohomology(export_record(node.cohomology), node.incoming, node.outgoing,
                             node.space.dimension, node.after.dimension)
        self.classical_receipt = {'spaces': len(self.provider.spaces), 'nodes': len(self.provider.nodes),
            'complete_native_frame_entries': frame_entries, 'literal_Q0_columns': literal_columns,
            'all_formal_words': word_checks, 'passed': True}
        return self.classical_receipt

    def node(self, weight, length):
        return self.provider.nodes[(tuple(weight), length)]

    def residual(self, weight, length, cochains, order):
        target_weight, target_length = shifted(weight, length, order)
        target = self.node(target_weight, target_length)
        count = len(cochains[0])
        values = [{} for _ in range(count)]
        for previous, columns in cochains.items():
            assert previous < order and len(columns) == count
            source_weight, source_length = correction_profile(weight, length, previous)
            direct = order - previous
            if direct > bare_order_bound(source_weight, source_length):
                continue
            source = self.provider.spaces[(source_weight, source_length)]
            for i, vector in enumerate(columns):
                polynomial = native.combine(source.finite_rows, vector)
                image = self.quantum.action(polynomial, direct)
                add_scaled(values[i], target.space.project(image), 1)
                self.residual_columns += 1
        assert all(not apply(target.outgoing, vector) for vector in values)
        classes = [{i: value for i, dual in enumerate(target.cohomology['duals'])
                    if (value := pairing(dual, vector))} for vector in values]
        return target, values, classes

    def family(self, record, initial=None):
        weight, length = tuple(record['weight']), record['length']
        node = self.node(weight, length)
        if initial is None:
            initial = node.cohomology['representatives']
        assert import_vectors(record['initial_representatives']) == initial
        assert all(not apply(node.outgoing, row) for row in initial)
        cochains = {0: [dict(row) for row in initial]}
        leading = [{i: Fraction(1)} for i in range(len(initial))]
        states = []
        for order, stage in enumerate(record['stages'], 1):
            assert stage['order'] == order and stage['old_parameters'] == len(leading)
            assert import_vectors(stage['old_leading']) == leading
            states.append((leading, cochains))
            target, values, classes = self.residual(weight, length, cochains, order)
            assert import_vectors(stage['complete_obstruction']) == classes
            assert stage['target_cohomology_dimension'] == target.cohomology['dimension']
            primitives = import_vectors(stage['boundary_primitives'])
            assert len(primitives) == len(leading)
            for value, coordinates, primitive in zip(values, classes, primitives):
                reconstructed = apply(target.incoming, primitive)
                add_scaled(reconstructed, apply(target.cohomology['representatives'], coordinates), 1)
                assert reconstructed == value
            admissible = import_vectors(stage['admissible_kernel'])
            kernel_certificate(classes, target.cohomology['dimension'], admissible, stage['kernel_certificate'])
            transformed = {k: [apply(columns, vector) for vector in admissible]
                           for k, columns in cochains.items()}
            transformed[order] = [{i: -value for i, value in apply(primitives, vector).items()}
                                  for vector in admissible]
            leading = [apply(leading, vector) for vector in admissible]
            homogeneous = self.node(*correction_profile(weight, length, order)).cohomology['representatives']
            assert stage['new_complete_homogeneous_cohomology_dimension'] == len(homogeneous)
            for k in transformed:
                transformed[k].extend([dict(row) for row in homogeneous] if k == order
                                      else [{} for _ in homogeneous])
            leading.extend({} for _ in homogeneous)
            assert stage['parameters_after_extension'] == len(leading)
            assert import_vectors(stage['new_leading']) == leading
            cochains = transformed
            self.family_stages += 1
        assert import_vectors(record['leading']) == leading
        assert {int(k): import_vectors(v) for k, v in record['cochains'].items()} == cochains
        return leading, cochains, states

    def incoming(self, weight, length, records, maximum=None):
        limit = min(weight[:2]) if maximum is None else min(min(weight[:2]), maximum)
        assert [record['incoming_order'] for record in records] == list(range(1, limit + 1))
        result = []
        for order, record in enumerate(records, 1):
            family = record['complete_source_family']
            expected_weight = (weight[0] - order, weight[1] - order,
                               *(value + order for value in weight[2:]))
            assert tuple(family['weight']) == expected_weight and family['length'] == length - 1 + order
            assert len(family['stages']) == order - 1
            _, cochains, _ = self.family(family)
            target, values, classes = self.residual(expected_weight, family['length'], cochains, order)
            assert target is self.node(weight, length)
            assert import_vectors(record['leading_target_images']) == classes
            primitives = import_vectors(record['target_boundary_primitives'])
            assert len(primitives) == len(classes)
            for value, coordinates, primitive in zip(values, classes, primitives):
                rebuilt = apply(target.incoming, primitive)
                add_scaled(rebuilt, apply(target.cohomology['representatives'], coordinates), 1)
                assert rebuilt == value
            result.extend(classes)
        return result

    def literal_completion(self, weight, length, record, through=None):
        columns = {int(k): one(value) for k, value in record['cochain_coordinates'].items()}
        polynomials = {int(k): decode_rows([value])[0] for k, value in record['native_cochains'].items()}
        assert set(columns) == set(polynomials)
        for order, vector in columns.items():
            source = self.provider.spaces[correction_profile(weight, length, order)]
            assert native.combine(source.finite_rows, vector) == polynomials[order]
        images = {}
        for previous, polynomial in polynomials.items():
            profile = correction_profile(weight, length, previous)
            for direct in range(bare_order_bound(*profile) + 1):
                add_scaled(images.setdefault(previous + direct, {}), self.quantum.action(polynomial, direct), 1)
        checked = []
        for order, image in images.items():
            if through is not None and order > through:
                continue
            target_profile = shifted(weight, length, order)
            assert not self.provider.spaces[target_profile].project(image)
            assert decode_rows([record['native_equation_polynomials'][str(order)]])[0] == image
            checked.append(order)
        assert sorted(checked) == record['all_zero_equation_orders']
        return columns, images

    def block(self, record):
        weight, length = tuple(record['weight']), record['length']
        node = self.node(weight, length)
        assert record['classical_cohomology_dimension'] == node.cohomology['dimension']
        assert len(record['all_outgoing_corrections']['stages']) == min(weight[2:])
        leading, cochains, _ = self.family(record['all_outgoing_corrections'])
        incoming = self.incoming(weight, length, record['all_incoming_sources'])
        dimension = node.cohomology['dimension']
        annihilator = import_vectors(record['survivor_annihilator'])
        assert all(not pairing(dual, vector) for dual in annihilator for vector in leading)
        survivor_rank = rank_lower(leading, dimension)
        assert rank_lower(annihilator, dimension) == len(annihilator) == dimension - survivor_rank
        equations = [{j: vector[i] for j, vector in enumerate(annihilator) if i in vector}
                     for i in range(dimension)]
        representatives, _ = check_cohomology(record['all_order_quotient'], incoming, equations,
                                              dimension, len(annihilator))
        assert record['all_order_leading_dimension'] == len(representatives)
        assert record['outgoing_survivor_dimension'] == survivor_rank
        assert record['all_incoming_image_rank'] == rank_lower(incoming, dimension)
        completions = record['complete_quantum_representatives']
        assert len(completions) == len(representatives)
        for representative, completion in zip(representatives, completions):
            columns = {int(k): one(value) for k, value in completion.items()}
            assert set(columns) == set(range(min(weight[2:]) + 1))
            assert columns[0] == apply(node.cohomology['representatives'], representative)
            equations = {}
            for previous, vector in columns.items():
                profile = correction_profile(weight, length, previous)
                polynomial = native.combine(self.provider.spaces[profile].finite_rows, vector)
                for direct in range(bare_order_bound(*profile) + 1):
                    add_scaled(equations.setdefault(previous + direct, {}),
                               self.quantum.action(polynomial, direct), 1)
            for order, image in equations.items():
                assert not self.provider.spaces[shifted(weight, length, order)].project(image)
        return {'passed': True, 'classical_dimension': dimension,
                'outgoing_survivor_dimension': survivor_rank,
                'incoming_rank': record['all_incoming_image_rank'],
                'all_order_dimension': len(representatives)}

    def candidate(self, record, block):
        weight, length = tuple(record['weight']), record['length']
        node = self.node(weight, length)
        polynomial = decode_rows([record['native_candidate']])[0]
        assert record['native_candidate_sha256'] == sha256(json.dumps(native.export_rows([polynomial]),
            sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        coordinates = node.space.project(polynomial)
        assert coordinates == one(record['candidate_coordinates'])
        assert not apply(node.outgoing, coordinates)
        classes = {i: value for i, dual in enumerate(node.cohomology['duals'])
                   if (value := pairing(dual, coordinates))}
        assert classes == one(record['candidate_classical_classes'])
        exact = apply(node.incoming, one(record['classical_exact_part_primitive']))
        add_scaled(exact, apply(node.cohomology['representatives'], classes), 1)
        assert exact == coordinates
        status = record['status']
        if status == 'classically_exact':
            assert not classes and record['first_page'] == 0
            return {'passed': True, 'status': status}
        assert classes
        if status == 'outgoing_lift':
            page = record['first_page']
            family = record['full_candidate_family_through_failure']
            assert len(family['stages']) == page
            leading, _, states = self.family(family, [coordinates])
            assert rank_lower(leading, 1) == 0
            assert all(rank_lower(old_leading, 1) == 1 for old_leading, _ in states)
            earlier, images = self.literal_completion(weight, length, record['earlier_corrections'], through=page - 1)
            old_leading, old_cochains = states[-1]
            freedom = import_vectors(record['all_parameter_freedom'])
            kernel_certificate(old_leading, 1, freedom, record['freedom_kernel_certificate'])
            _, _, all_obstructions = self.residual(weight, length, old_cochains, page)
            indeterminacy = [apply(all_obstructions, vector) for vector in freedom]
            assert indeterminacy == import_vectors(record['all_fixed_leading_indeterminacy'])
            joined = [{(k, i): value for k, columns in old_cochains.items()
                       for i, value in columns[j].items()} for j in range(len(old_leading))]
            chosen = {(k, i): value for k, vector in earlier.items() for i, value in vector.items()}
            parameters = vector_span(joined).express(chosen)
            assert apply(old_leading, parameters) == {0: Fraction(1)}
            target_weight, target_length = shifted(weight, length, page)
            target = self.node(target_weight, target_length)
            actual = target.space.project(images.get(page, {}))
            assert actual == one(record['target_native_obstruction'])
            target_classes = {i: value for i, dual in enumerate(target.cohomology['duals'])
                              if (value := pairing(dual, actual))}
            assert target_classes == one(record['target_obstruction'])
            dual = one(record['target_cohomology_dual'])
            assert all(not pairing(dual, vector) for vector in indeterminacy)
            native_dual = apply(target.cohomology['duals'], dual)
            assert native_dual == one(record['target_native_dual'])
            lower = self.incoming(target_weight, target_length,
                                  record['all_lower_target_incoming_sources'], maximum=page - 1)
            assert lower == import_vectors(record['all_lower_target_incoming_images'])
            assert all(not pairing(dual, value) for value in lower)
            assert all(not pairing(native_dual, value) for value in target.incoming)
            assert pairing(dual, target_classes) == Fraction(record['obstruction_pairing']) != 0
        else:
            leading, _, _ = self.family(record['complete_fixed_leading_family'], [coordinates])
            assert rank_lower(leading, 1) == 1
            completion, _ = self.literal_completion(weight, length, record['literal_candidate_completion'])
            assert completion[0] == coordinates
            incoming = []
            first_incoming = None
            for source in block['all_incoming_sources']:
                incoming.extend(import_vectors(source['leading_target_images']))
                if first_incoming is None and contained(vector_span(incoming), classes):
                    first_incoming = source['incoming_order']
            if status == 'all_order_survivor':
                assert first_incoming is None
                dual = one(record['complete_incoming_annihilating_dual'])
                native_dual = apply(node.cohomology['duals'], dual)
                assert native_dual == one(record['complete_native_incoming_annihilating_dual'])
                assert all(not pairing(dual, value) for value in incoming)
                assert all(not pairing(native_dual, value) for value in node.incoming)
                assert pairing(native_dual, coordinates) == Fraction(record['survivor_pairing']) != 0
            else:
                assert status == 'incoming_boundary' and first_incoming == record['first_page']
                witness = record['explicit_quantum_boundary']
                source_weight, source_length = tuple(witness['source_weight']), witness['source_length']
                assert source_weight == (weight[0] - first_incoming, weight[1] - first_incoming,
                                          *(value + first_incoming for value in weight[2:]))
                assert source_length == length - 1 + first_incoming
                assert witness['common_first_image_order'] == first_incoming
                image = {}
                for previous, row in witness['native_source_cochains'].items():
                    previous = int(previous)
                    polynomial = decode_rows([row])[0]
                    profile = correction_profile(source_weight, source_length, previous)
                    assert all(charges(word) == profile for word in polynomial)
                    for direct in range(bare_order_bound(*profile) + 1):
                        add_scaled(image.setdefault(previous + direct, {}), self.quantum.action(polynomial, direct), 1)
                assert set(map(int, witness['native_full_quantum_boundary'])) == set(image)
                for order, polynomial in image.items():
                    assert polynomial == decode_rows([witness['native_full_quantum_boundary'][str(order)]])[0]
                    target = self.provider.spaces[shifted(source_weight, source_length, order)]
                    vector = target.project(polynomial)
                    assert vector == one(witness['full_quantum_boundary_coordinates'][str(order)])
                    if order < first_incoming:
                        assert not vector
                    elif order == first_incoming:
                        assert vector == coordinates
        return {'passed': True, 'status': status, 'first_page': record['first_page'],
                'literal_candidate_link_verified': True}


def verify(provider, block, candidates=()):
    start = time.monotonic_ns()
    checker = CompleteBlockChecker(provider)
    classical = checker.verify_classical_inputs()
    result = {'passed': True, 'method': 'Complete block elimination, literal equations, exact kernels and rank minors',
              'classical_inputs': classical, 'block': checker.block(block),
              'candidates': [checker.candidate(row, block) for row in candidates],
              'all_exact_gauge_freedom': 'Finite triangular full-Q boundary reconstruction',
              'shared_mathematical_inputs': ['Native Q1/Q2 kernels and complete all-loop arity/nilpotence theorem',
                                             'Formal enumeration, character dimensions and native trace evaluator'],
              'independent_parts': ['Literal Taylor Q0', 'All classical rank/kernel/dual certificates',
                                     'Every coupled residual and small obstruction kernel',
                                     'Every complete homogeneous basis and literal candidate link'],
              'residual_columns_reconstructed': checker.residual_columns,
              'complete_family_stages': checker.family_stages,
              'wall_ns': time.monotonic_ns() - start}
    native.save_json(provider.workdir / 'QUANTUM_BLOCK_CHECK.json', result)
    return result
