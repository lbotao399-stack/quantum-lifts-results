"""Complete cohomology via the finite-identity exact sequence.

This is an optional algebraic implementation, independent of any stable
acyclicity assumption.  It retains the complete formal cohomology image,
all new finite cycles, explicit native duals, and every homogeneous cycle.
It uses identities only in the centre and next space; no next-next space
or next-next identity differential is required.
"""
from __future__ import annotations

from fractions import Fraction

from flint import fmpq_mat, nmod_mat

from exact_linear import (ExactSpan, add_scaled, apply, cohomology, export_record,
                          export_vectors, kernel, matrix, pairing,
                          quotient_by_formal, row_entries)
from native_space import primes


def modular_columns(columns, nrows, expected_rank):
    """An explicit complete-rank lower certificate at a good exact prime."""
    if not expected_rank:
        assert all(not vector for vector in columns)
        return [], {"rank": 0, "prime": 1000003, "columns": []}
    for prime in primes():
        if any(Fraction(value).denominator % prime == 0
               for vector in columns for value in vector.values()):
            continue
        value = nmod_mat(nrows, len(columns), prime)
        for j, vector in enumerate(columns):
            for i, coefficient in vector.items():
                rational = Fraction(coefficient)
                value[i, j] = rational.numerator * pow(rational.denominator, -1, prime) % prime
        reduced, rank = value.rref()
        if rank < expected_rank:
            continue
        assert rank == expected_rank
        pivots, column = [], 0
        for row in range(rank):
            while not reduced[row, column]:
                column += 1
            pivots.append(column)
            column += 1
        return pivots, {"rank": rank, "prime": prime, "columns": pivots}
    raise AssertionError("unreachable")


def functional_on_span(columns, values, dimension):
    """Extend prescribed compatible values to an explicit ambient dual."""
    assert len(columns) == len(values)
    if not any(values):
        return {}
    reduced, rank = matrix(columns, dimension).rref()
    selected = [min(row) for row in row_entries(reduced, rank)]
    assert rank
    chosen = [columns[index] for index in selected]
    transposed, same_rank = matrix(chosen, dimension).transpose().rref()
    assert same_rank == rank
    coordinates = [min(row) for row in row_entries(transposed, rank)]
    square = fmpq_mat([[str(vector.get(index, 0)) for index in coordinates] for vector in chosen])
    rhs = fmpq_mat([[str(values[index])] for index in selected])
    solution = square.solve(rhs)
    dual = {index: Fraction(str(solution[i, 0])) for i, index in enumerate(coordinates)
            if solution[i, 0]}
    assert [pairing(dual, vector) for vector in columns] == values
    return dual


def descend_dual(formal_dual, projection, basis_indices):
    finite_dual = {i: formal_dual.get(index, 0) for i, index in enumerate(basis_indices)
                   if formal_dual.get(index, 0)}
    assert [pairing(finite_dual, vector) for vector in projection] == [
        formal_dual.get(i, 0) for i in range(len(projection))]
    return finite_dual


def complete_identity_cohomology(*, formal_incoming, formal_outgoing, formal_h,
                                centre_projection, centre_basis_indices,
                                centre_relations, target_relations, target_free,
                                finite_incoming, finite_outgoing,
                                centre_dimension, target_dimension):
    """Return complete finite H and fortuity from exact complete input spaces.

    All matrices use target rows/source columns.  Target identities must be
    in the normalized free-coordinate basis supplied by NativeSpace.  The
    caller supplies complete formal and finite maps; no archived answer is
    an input.  The small identity calculation is exact over Q.
    """
    formal_target_dimension = max((max(vector, default=-1) for vector in formal_outgoing + target_relations),
                                  default=-1) + 1
    assert len(formal_outgoing) == len(centre_projection)
    assert len(finite_outgoing) == centre_dimension == len(centre_basis_indices)
    assert len(target_relations) == len(target_free)
    assert all(vector.get(index, 0) == int(i == j)
               for i, vector in enumerate(target_relations) for j, index in enumerate(target_free))
    assert all(not apply(formal_outgoing, vector) for vector in formal_incoming)

    # A complete formal image basis and exact preimages.  Only pivots already
    # proved independent by the full formal kernel calculation are inserted.
    image_span = ExactSpan()
    for index in formal_h["kernel_certificate"]["pivots"]:
        assert image_span.append(formal_outgoing[index], index)
    assert len(image_span.selected) == formal_h["outgoing_rank"]
    assert all(not image_span.reduce(vector)[0] for vector in formal_outgoing)

    # The residual is an exact coordinate projection to coker(Q0_formal).
    # Its kernel on all target identities is precisely I_next intersect imQ0.
    residuals = [image_span.reduce(vector)[0] for vector in target_relations]
    q_identity = []
    for relation in centre_relations:
        image = apply(formal_outgoing, relation)
        coordinates = {j: image.get(index, 0) for j, index in enumerate(target_free)
                       if image.get(index, 0)}
        assert apply(target_relations, coordinates) == image
        q_identity.append(coordinates)
    identity_h = cohomology(q_identity, residuals, len(target_relations), formal_target_dimension)
    defect_vectors = [apply(target_relations, vector) for vector in identity_h["representatives"]]
    new_formal_cycles = [image_span.express(vector) for vector in defect_vectors]
    assert [apply(formal_outgoing, vector) for vector in new_formal_cycles] == defect_vectors

    # A target identity is normalized on target_free, so every functional on
    # its relation coordinates extends explicitly to these ambient indices.
    new_formal_duals = []
    for relation_dual in identity_h["duals"]:
        target_dual = {target_free[index]: coefficient for index, coefficient in relation_dual.items()}
        source_dual = {i: value for i, vector in enumerate(formal_outgoing)
                       if (value := pairing(target_dual, vector))}
        assert all(not pairing(source_dual, vector) for vector in centre_relations)
        new_formal_duals.append(source_dual)

    # Closed centre identities can kill formal cohomology.  Keep their full
    # image; nonclosed identities must not be treated as cohomology classes.
    closed_identities, _ = kernel(q_identity, len(target_relations))
    closed_polynomials = [apply(centre_relations, vector) for vector in closed_identities]
    killed_formal_classes = [{i: value for i, dual in enumerate(formal_h["duals"])
                              if (value := pairing(dual, vector))} for vector in closed_polynomials]
    surviving_formal = cohomology(killed_formal_classes,
        [{} for _ in range(formal_h["dimension"])], formal_h["dimension"], 0)
    old_formal_cycles = [apply(formal_h["representatives"], vector)
                         for vector in surviving_formal["representatives"]]
    old_formal_duals = []
    for quotient_dual in surviving_formal["duals"]:
        preliminary = apply(formal_h["duals"], quotient_dual)
        values = [pairing(preliminary, vector) for vector in centre_relations]
        relation_correction = functional_on_span(q_identity, values, len(target_relations))
        target_correction = {target_free[index]: coefficient
                             for index, coefficient in relation_correction.items()}
        corrected = dict(preliminary)
        for index, vector in enumerate(formal_outgoing):
            value = pairing(target_correction, vector)
            if value:
                add_scaled(corrected, {index: Fraction(1)}, -value)
        assert all(not pairing(corrected, vector) for vector in centre_relations)
        # Make the chosen section orthogonal to every new finite class.
        for vector, dual in zip(new_formal_cycles, new_formal_duals):
            add_scaled(corrected, dual, -pairing(corrected, vector))
        old_formal_duals.append(corrected)

    formal_cycles = old_formal_cycles + new_formal_cycles
    formal_duals = old_formal_duals + new_formal_duals
    representatives = [apply(centre_projection, vector) for vector in formal_cycles]
    duals = [descend_dual(vector, centre_projection, centre_basis_indices) for vector in formal_duals]
    for i, dual in enumerate(duals):
        assert all(not pairing(dual, vector) for vector in finite_incoming)
        assert [pairing(dual, vector) for vector in representatives] == [
            int(i == j) for j in range(len(representatives))]
    assert all(not apply(finite_outgoing, vector) for vector in representatives)

    finite_outgoing_rank = formal_h["outgoing_rank"] - len(identity_h["kernel"])
    dimension = surviving_formal["dimension"] + identity_h["dimension"]
    finite_incoming_rank = centre_dimension - finite_outgoing_rank - dimension
    assert min(finite_outgoing_rank, finite_incoming_rank, dimension) >= 0
    boundary_indices, incoming_minor = modular_columns(finite_incoming, centre_dimension, finite_incoming_rank)
    _, outgoing_minor = modular_columns(finite_outgoing, target_dimension, finite_outgoing_rank)
    boundaries = [finite_incoming[index] for index in boundary_indices]
    cycles = boundaries + representatives
    assert len(cycles) == centre_dimension - finite_outgoing_rank
    # The incoming minor proves the boundaries independent. The full dual
    # identity pairing proves the additional cycles independent modulo them.
    # Their number and the outgoing minor prove this is the entire kernel.
    assert all(not apply(finite_outgoing, vector) for vector in boundaries)
    proof = {
        "formal_cokernel_residuals_of_all_target_identities": export_vectors(residuals),
        "Q0_on_all_centre_identities": export_vectors(q_identity),
        "identity_intersection_quotient": export_record(identity_h),
        "all_closed_centre_identities": export_vectors(closed_identities),
        "closed_identity_formal_classes": export_vectors(killed_formal_classes),
        "surviving_formal_quotient": export_record(surviving_formal),
        "all_new_formal_preimages": export_vectors(new_formal_cycles),
        "no_next_next_identity_space_required": True,
        "formal_acyclicity_assumed": False}
    finite_h = {"dimension": dimension, "incoming_rank": finite_incoming_rank,
        "outgoing_rank": finite_outgoing_rank, "kernel": cycles,
        "kernel_certificate": {"basis_kind": "boundaries-and-cohomology",
                               "rank": finite_outgoing_rank, "outgoing_minor": outgoing_minor},
        "boundary_basis": boundaries, "boundary_source_indices": boundary_indices,
        "boundary_basis_kind": "selected incoming columns", "incoming_minor": incoming_minor,
        "representatives": representatives, "duals": duals,
        "identity_sequence_proof": proof}
    quotient = quotient_by_formal(finite_h, formal_h, centre_projection)
    assert quotient["dimension"] == identity_h["dimension"]
    assert quotient["formal_image_dimension"] == surviving_formal["dimension"]
    return finite_h, quotient


def cohomology_from_spaces(predecessor, centre, following, formal_maps=None, finite_maps=None, formal_h=None):
    """Cached-provider adapter; all arguments are freshly built complete spaces."""
    if formal_maps is None:
        from native_space import native
        formal_maps = [[target.formal_coordinates(native.q(row)) for row in source.rows]
                       for source, target in ((predecessor, centre), (centre, following))]
    if finite_maps is None:
        finite_maps = [[apply(target.projection, formal_map[index]) for index in source.basis_indices]
                       for source, target, formal_map in
                       ((predecessor, centre, formal_maps[0]), (centre, following, formal_maps[1]))]
    if formal_h is None:
        formal_h = cohomology(formal_maps[0], formal_maps[1],
                              centre.formal_dimension, following.formal_dimension)
    finite_h, quotient = complete_identity_cohomology(
        formal_incoming=formal_maps[0], formal_outgoing=formal_maps[1], formal_h=formal_h,
        centre_projection=centre.projection, centre_basis_indices=centre.basis_indices,
        centre_relations=centre.relations, target_relations=following.relations,
        target_free=following.relation_proof["independent_free_rows"],
        finite_incoming=finite_maps[0], finite_outgoing=finite_maps[1],
        centre_dimension=centre.dimension, target_dimension=following.dimension)
    return {"formal_cohomology": formal_h, "finite_cohomology": finite_h, "fortuity": quotient,
            "formal_maps": formal_maps, "finite_maps": finite_maps}
