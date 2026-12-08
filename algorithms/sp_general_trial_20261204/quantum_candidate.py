"""Bind a literal discovered cochain to its complete perturbative decision."""
from fractions import Fraction
from hashlib import sha256
import json

from exact_linear import (ExactSpan, add_scaled, apply, export_vectors,
                          import_vectors, kernel, pairing)
from native_space import native
from quantum_lift import LiftFamily, all_incoming, shifted_back
from quantum_native import bare_order_bound, correction_profile, shifted


def span(columns):
    result = ExactSpan()
    for index, vector in enumerate(columns):
        result.append(vector, index)
    return result


def contains(space, vector):
    try:
        space.express(vector)
        return True
    except ValueError:
        return False


def literal_series(provider, weight, length, columns):
    return {int(order): native.combine(provider.space(*correction_profile(weight, length, int(order))).finite_rows,
                                       vector)
            for order, vector in columns.items()}


def quantum_series(provider, weight, length, polynomials):
    images = {}
    for previous, polynomial in polynomials.items():
        source_weight, source_length = correction_profile(weight, length, previous)
        for order in range(bare_order_bound(source_weight, source_length) + 1):
            add_scaled(images.setdefault(previous + order, {}),
                       provider.quantum.action(polynomial, order), 1)
    coordinates = {}
    for order, polynomial in sorted(images.items()):
        target_weight, target_length = shifted(weight, length, order)
        if min(target_weight) < 0:
            assert not polynomial
            coordinates[order] = {}
        else:
            coordinates[order] = provider.space(target_weight, target_length).project(polynomial)
    return images, coordinates


def completion_check(provider, weight, length, columns, through=None):
    polynomials = literal_series(provider, weight, length, columns)
    images, coordinates = quantum_series(provider, weight, length, polynomials)
    checked = sorted(order for order in coordinates if through is None or order <= through)
    assert all(not coordinates[order] for order in checked)
    return {'cochain_coordinates': {str(k): export_vectors([value])[0] for k, value in columns.items()},
            'native_cochains': {str(k): native.export_rows([value])[0] for k, value in polynomials.items()},
            'all_zero_equation_orders': checked,
            'native_equation_polynomials': {str(k): native.export_rows([images[k]])[0] for k in checked}}


def incoming_boundary(provider, weight, length, candidate_coordinates, classes, incoming_records, page):
    selected_records = [row for row in incoming_records if row['incoming_order'] <= page]
    columns = [column for row in selected_records
               for column in import_vectors(row['leading_target_images'])]
    coefficients = span(columns).express(classes)
    base_weight, base_length = shifted_back(weight, length, page)
    source = {}
    offset = 0
    for row in selected_records:
        order = row['incoming_order']
        family = row['complete_source_family']
        count = len(row['leading_target_images'])
        selected = {i: coefficients[offset + i] for i in range(count) if offset + i in coefficients}
        offset += count
        for previous, vectors in family['cochains'].items():
            previous = int(previous)
            coordinates = apply(import_vectors(vectors), selected)
            profile = correction_profile(tuple(family['weight']), family['length'], previous)
            polynomial = native.combine(provider.space(*profile).finite_rows, coordinates)
            add_scaled(source.setdefault(page - order + previous, {}), polynomial, 1)
    _, image_coordinates = quantum_series(provider, base_weight, base_length, source)
    assert all(not vector for order, vector in image_coordinates.items() if order < page)
    difference = dict(candidate_coordinates)
    add_scaled(difference, image_coordinates.get(page, {}), -1)
    node = provider.node(weight, length)
    exact_classes, primitive = node.split_closed(difference)
    assert not exact_classes
    add_scaled(source.setdefault(page, {}), native.combine(node.before.finite_rows, primitive), 1)
    image_polynomials, image_coordinates = quantum_series(provider, base_weight, base_length, source)
    assert all(not vector for order, vector in image_coordinates.items() if order < page)
    assert image_coordinates[page] == candidate_coordinates
    return {'source_weight': base_weight, 'source_length': base_length,
            'common_first_image_order': page,
            'incoming_image_coefficients': export_vectors([coefficients])[0],
            'native_source_cochains': {str(k): native.export_rows([value])[0] for k, value in source.items()},
            'native_full_quantum_boundary': {str(k): native.export_rows([value])[0]
                                            for k, value in image_polynomials.items()},
            'full_quantum_boundary_coordinates': {str(k): export_vectors([value])[0]
                                                 for k, value in image_coordinates.items()},
            'leading_boundary_equals_literal_candidate': True}


def decide_candidate(provider, weight, length, polynomial, block_record, output_prefix):
    """No mixing with another leading class is allowed in this query.

    Every later homogeneous correction remains free.  The entire block's
    incoming images are used, and the literal candidate's exact part is
    retained, so an unrelated survivor cannot certify this cochain.
    """
    weight = tuple(weight)
    node = provider.node(weight, length)
    coordinates = node.space.project(polynomial)
    classes, classical_primitive = node.split_closed(coordinates)
    base = {'rank': provider.rank, 'weight': weight, 'length': length,
            'native_candidate': native.export_rows([polynomial])[0],
            'native_candidate_sha256': sha256(json.dumps(native.export_rows([polynomial]),
                sort_keys=True, separators=(',', ':')).encode()).hexdigest(),
            'candidate_coordinates': export_vectors([coordinates])[0],
            'candidate_classical_classes': export_vectors([classes])[0],
            'classical_exact_part_primitive': export_vectors([classical_primitive])[0],
            'leading_class_fixed': True, 'all_later_homogeneous_freedom_retained': True,
            'physical_or_instanton_claim': False}
    if not classes:
        base.update(status='classically_exact', first_page=0)
        native.save_json(provider.workdir / (output_prefix + '.json.gz'), base)
        return base

    family = LiftFamily(provider, weight, length, [coordinates])
    for order in range(1, min(weight[2:]) + 1):
        target, values, obstruction, primitives = family.residual(order)
        old_leading = [dict(row) for row in family.leading]
        old_cochains = {k: [dict(row) for row in vectors] for k, vectors in family.cochains.items()}
        particular = span(old_leading).express({0: Fraction(1)})
        freedom, freedom_proof = kernel(old_leading, 1)
        indeterminacy = [apply(obstruction, vector) for vector in freedom]
        actual_obstruction = apply(obstruction, particular)
        family.extend(order)
        if contains(span(family.leading), {0: Fraction(1)}):
            continue
        transpose = [{j: vector[i] for j, vector in enumerate(indeterminacy) if i in vector}
                     for i in range(target.cohomology['dimension'])]
        duals, dual_proof = kernel(transpose, len(indeterminacy))
        dual = next(row for row in duals if pairing(row, actual_obstruction))
        native_dual = apply(target.cohomology['duals'], dual)
        assert all(not pairing(native_dual, row) for row in target.incoming)
        lower_images, lower_records = all_incoming(provider, target.space.weight, target.space.length,
                                                   maximum_order=order - 1)
        assert all(not pairing(dual, row) for row in lower_images)
        chosen = {k: apply(vectors, particular) for k, vectors in old_cochains.items()}
        base.update(status='outgoing_lift', first_page=order,
            earlier_corrections=completion_check(provider, weight, length, chosen, through=order - 1),
            target_weight=target.space.weight, target_length=target.space.length,
            full_candidate_family_through_failure=family.exported(),
            all_fixed_leading_indeterminacy=export_vectors(indeterminacy),
            all_parameter_freedom=export_vectors(freedom), freedom_kernel_certificate=freedom_proof,
            target_obstruction=export_vectors([actual_obstruction])[0],
            target_native_obstruction=export_vectors([apply(values, particular)])[0],
            target_cohomology_dual=export_vectors([dual])[0],
            target_native_dual=export_vectors([native_dual])[0],
            obstruction_pairing=str(pairing(dual, actual_obstruction)),
            dual_kernel_certificate=dual_proof,
            all_lower_target_incoming_images=export_vectors(lower_images),
            all_lower_target_incoming_sources=lower_records)
        native.save_json(provider.workdir / (output_prefix + '.json.gz'), base)
        return base

    particular = span(family.leading).express({0: Fraction(1)})
    chosen = {k: apply(vectors, particular) for k, vectors in family.cochains.items()}
    assert chosen[0] == coordinates
    base['literal_candidate_completion'] = completion_check(provider, weight, length, chosen)
    base['complete_fixed_leading_family'] = family.exported()
    incoming = []
    for row in block_record['all_incoming_sources']:
        incoming.extend(import_vectors(row['leading_target_images']))
        if contains(span(incoming), classes):
            base.update(status='incoming_boundary', first_page=row['incoming_order'],
                explicit_quantum_boundary=incoming_boundary(provider, weight, length, coordinates, classes,
                    block_record['all_incoming_sources'], row['incoming_order']))
            native.save_json(provider.workdir / (output_prefix + '.json.gz'), base)
            return base
    quotient_duals = import_vectors(block_record['all_order_quotient']['duals'])
    dual = next(row for row in quotient_duals if pairing(row, classes))
    native_dual = apply(node.cohomology['duals'], dual)
    assert all(not pairing(dual, row) for row in incoming)
    assert all(not pairing(native_dual, row) for row in node.incoming)
    assert pairing(native_dual, coordinates) == pairing(dual, classes)
    base.update(status='all_order_survivor', first_page=None,
                complete_incoming_annihilating_dual=export_vectors([dual])[0],
                complete_native_incoming_annihilating_dual=export_vectors([native_dual])[0],
                survivor_pairing=str(pairing(dual, classes)))
    native.save_json(provider.workdir / (output_prefix + '.json.gz'), base)
    return base
