"""Direct finite-strip check of the correction-family algorithm.

This verifier does not import LiftFamily or its elimination procedure.  It
constructs every native Q0/Q1/Q2 column in the complete finite strip, forms
the two full quantum matrices, and solves their exact kernels.  The native
letter/color kernels and NativeSpace realization are explicitly shared.
"""
from fractions import Fraction

from exact_linear import ExactSpan, apply, export_vectors, import_vectors, kernel, pairing
from native_space import native
from quantum_native import bare_order_bound


def span(vectors):
    result = ExactSpan()
    for index, vector in enumerate(vectors):
        result.append(vector, index)
    return result


def same_span(first, second):
    a, b = span(first), span(second)
    assert len(a.selected) == len(b.selected)
    for vector in first:
        b.express(vector)
    for vector in second:
        a.express(vector)
    return len(a.selected)


def direct_strip_check(provider, weight, length, expected, output_prefix='quantum'):
    assert weight[0] >= weight[1]
    excess = sum(weight) - length
    dotted_spin = weight[0] - weight[1]
    flavours = tuple(value + weight[1] for value in weight[2:])
    endpoint = min(flavours)

    def profile(level, degree):
        return ((level + dotted_spin, level, *(value - level for value in flavours)),
                sum(flavours) + dotted_spin - level - degree)

    strips = {}
    for degree in (excess + 1, excess, excess - 1):
        assert degree >= 0
        strips[degree] = [provider.space(*profile(level, degree))
                          for level in range(endpoint + 1)]

    def offsets(spaces):
        result = [0]
        for space in spaces:
            result.append(result[-1] + space.dimension)
        return result

    def full_map(degree):
        sources, targets = strips[degree], strips[degree - 1]
        source_offsets, target_offsets = offsets(sources), offsets(targets)
        columns, checks = [], []
        for level, source in enumerate(sources):
            local = [{} for _ in range(source.dimension)]
            for order in range(bare_order_bound(source.weight, source.length) + 1):
                reached = level + order
                if reached > endpoint:
                    continue
                target = targets[reached]
                assert target.weight[:2] == (source.weight[0] + order, source.weight[1] + order)
                assert target.length == source.length + 1 - order
                if order == 0:
                    images = provider.differential(source.weight, source.length)
                else:
                    images = [provider.action(source, {j: Fraction(1)}, order)
                              for j in range(source.dimension)]
                    for relation in source.relation_polynomials:
                        assert not target.project(provider.quantum.action(relation, order))
                assert len(images) == source.dimension
                for j, image in enumerate(images):
                    for i, coefficient in image.items():
                        local[j][target_offsets[reached] + i] = coefficient
                checks.append({'level': level, 'order': order,
                               'source_dimension': source.dimension,
                               'target_dimension': target.dimension,
                               'all_source_relations': len(source.relations),
                               'nonzero_entries': sum(map(len, images))})
            columns.extend(local)
        assert len(columns) == source_offsets[-1]
        return columns, source_offsets, target_offsets, checks

    incoming, source_offsets, middle_offsets, incoming_checks = full_map(excess + 1)
    outgoing, middle_again, target_offsets, outgoing_checks = full_map(excess)
    assert middle_offsets == middle_again
    assert all(not apply(outgoing, column) for column in incoming), 'Full quantum matrix squared is nonzero'
    first_coordinate = middle_offsets[weight[1]]
    surviving_cycles, cycle_proof = kernel(outgoing[first_coordinate:], target_offsets[-1])
    cycles = [{first_coordinate + i: value for i, value in vector.items()}
              for vector in surviving_cycles]
    prefix = [{i: value for i, value in vector.items() if i < first_coordinate}
              for vector in incoming]
    allowed_sources, source_proof = kernel(prefix, first_coordinate)
    boundaries = [apply(incoming, vector) for vector in allowed_sources]
    assert all(all(i >= first_coordinate for i in vector) for vector in boundaries)

    centre = provider.node(weight, length)
    stop_coordinate = middle_offsets[weight[1] + 1]

    def leading_classes(vectors):
        result = []
        for vector in vectors:
            leading = {i - first_coordinate: value for i, value in vector.items()
                       if first_coordinate <= i < stop_coordinate}
            assert not apply(centre.outgoing, leading)
            result.append({i: value for i, dual in enumerate(centre.cohomology['duals'])
                           if (value := pairing(dual, leading))})
        return result

    survivor_leading = leading_classes(cycles)
    boundary_leading = leading_classes(boundaries)
    recursive_survivors = import_vectors(expected['all_outgoing_corrections']['leading'])
    recursive_boundaries = [vector for stage in expected['all_incoming_sources']
                            for vector in import_vectors(stage['leading_target_images'])]
    survivor_dimension = same_span(survivor_leading, recursive_survivors)
    boundary_dimension = same_span(boundary_leading, recursive_boundaries)
    all_order_dimension = survivor_dimension - boundary_dimension
    assert all_order_dimension == expected['all_order_leading_dimension']
    assert survivor_dimension == expected['outgoing_survivor_dimension']
    assert boundary_dimension == expected['all_incoming_image_rank']
    record = {'passed': True, 'method': 'All native columns; full finite-strip Q matrix; exact rational kernels',
              'shared_inputs': ['NativeSpace bases and exact finite projections',
                                'Pinned native Q0/Q1/Q2 polynomial kernels'],
              'rank': provider.rank, 'weight': weight, 'length': length,
              'strip_endpoint': endpoint, 'source_offsets': source_offsets,
              'middle_offsets': middle_offsets, 'target_offsets': target_offsets,
              'all_incoming_columns': len(incoming), 'all_outgoing_columns': len(outgoing),
              'all_quantum_nilpotence_columns': len(incoming),
              'incoming_checks': incoming_checks, 'outgoing_checks': outgoing_checks,
              'cycle_kernel_certificate': cycle_proof,
              'full_boundary_prefix_kernel_certificate': source_proof,
              'survivor_leading': export_vectors(survivor_leading),
              'boundary_leading': export_vectors(boundary_leading),
              'outgoing_survivor_dimension': survivor_dimension,
              'all_incoming_image_rank': boundary_dimension,
              'all_order_leading_dimension': all_order_dimension,
              'full_incoming': export_vectors(incoming), 'full_outgoing': export_vectors(outgoing)}
    native.save_json(provider.workdir / (output_prefix + '-direct-check.json.gz'), record)
    return record
