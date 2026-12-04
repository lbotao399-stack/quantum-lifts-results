"""Certified zero-only fortuity bound from character-saturated integer frames.

This module never declares a positive quotient dimension. A positive upper
bound remains unresolved and must go through the complete rational solver.
"""
from __future__ import annotations

import numpy as np
from flint import fmpz, nmod_mat


def _matrix(values, prime):
    values = np.asarray(values)
    if values.ndim != 2 or not np.issubdtype(values.dtype, np.integer):
        raise ValueError("A two-dimensional integer matrix is required")
    # Build empty matrices with their actual dimensions, not through [].
    if not values.size:
        return nmod_mat(values.shape[0], values.shape[1], prime)
    return nmod_mat([[int(value) % prime for value in row] for row in values], prime)


def _minor(values, prime):
    rows, columns = values.nrows(), values.ncols()
    if not rows or not columns:
        return {"rank": 0, "rows": [], "columns": [], "determinant": 1}
    reduced, rank = values.rref()
    chosen_columns, column = [], 0
    for row in range(rank):
        while not reduced[row, column]:
            column += 1
        chosen_columns.append(column)
        column += 1
    if not rank:
        return {"rank": 0, "rows": [], "columns": [], "determinant": 1}
    transpose = nmod_mat(rank, rows,
        [values[row, col] for col in chosen_columns for row in range(rows)], prime)
    reduced_transpose, transposed_rank = transpose.rref()
    assert rank == transposed_rank
    chosen_rows, column = [], 0
    for row in range(rank):
        while not reduced_transpose[row, column]:
            column += 1
        chosen_rows.append(column)
        column += 1
    square = nmod_mat(rank, rank,
        [values[row, col] for row in chosen_rows for col in chosen_columns], prime)
    determinant = int(square.det())
    assert determinant
    return {"rank": rank, "rows": chosen_rows, "columns": chosen_columns,
            "determinant": determinant}


def certify(source_table, source_frame, stable_matrix, stable_rank,
            finite_image_table, prime):
    """Return a rigorous upper bound conditional on the checked native packet.

    ``stable_matrix`` is the full integer literal Q0 matrix, with the same
    native-word column order as ``stable_rank``. ``finite_image_table`` is
    the integer-frame evaluation modulo p of the independent stable-image
    rows selected in that certificate. Source frames are the complete
    skeleton direct sum, with local ``minor_rows`` and coordinate offsets.

    The caller and independent reviewer must establish the complete exact
    character counts, literal integer bases/Q0, integer frame provenance,
    and full rational rank certificate. The modular values alone are not
    those mathematical inputs.
    """
    prime = int(prime)
    if not fmpz(prime).is_prime():
        raise ValueError("The coefficient modulus must be prime")
    if not stable_rank.get("completed"):
        raise ValueError("A completed exact rational stable-image rank is required")
    if getattr(stable_matrix, "ndim", None) != 2 or not np.issubdtype(
            stable_matrix.dtype, np.integer):
        raise ValueError("The full literal differential must be an integer matrix")
    source_table = np.asarray(source_table)
    if source_table.ndim != 2 or not np.issubdtype(source_table.dtype, np.integer):
        raise ValueError("The source frame must be an integer matrix modulo p")
    source_count, finite_dimension = source_table.shape
    if source_count != stable_matrix.shape[0]:
        raise ValueError("Source frame and literal differential have different sources")
    if finite_dimension != int(source_frame["dimension"]):
        raise ValueError("Source frame does not have its complete character dimension")
    rank = int(stable_rank["rank"])
    chosen_columns = [int(value) for value in stable_rank["columns"]]
    chosen_rows = [int(value) for value in stable_rank["rows"]]
    if len(chosen_columns) != rank or len(set(chosen_columns)) != rank:
        raise ValueError("Invalid stable-image minor columns")
    if len(chosen_rows) != rank or len(set(chosen_rows)) != rank:
        raise ValueError("Invalid stable-image minor rows")
    if int(stable_rank["determinant"]) % prime == 0:
        raise ValueError("The selected stable-image minor is not a unit modulo p")
    if any(value < 0 or value >= stable_matrix.shape[1] for value in chosen_columns):
        raise ValueError("Stable-image column outside the literal matrix")
    if any(value < 0 or value >= source_count for value in chosen_rows):
        raise ValueError("Stable-image row outside the literal matrix")
    finite_image_table = np.asarray(finite_image_table)
    if finite_image_table.ndim != 2 or finite_image_table.shape[0] != rank:
        raise ValueError("Finite image must evaluate the selected complete stable image")

    image_rows, free_source_rows, blocks = [], [], []
    seen_source, seen_coordinates = set(), set()
    for block in source_frame["samples"]["blocks"]:
        indices = [int(value) for value in block["source_indices"]]
        dimension = int(block["dimension"])
        offset = int(block.get("coordinate_offset", len(seen_coordinates)))
        coordinates = list(range(offset, offset + dimension))
        if len(set(indices)) != len(indices) or seen_source.intersection(indices):
            raise ValueError("Source skeleton blocks overlap")
        if any(value < 0 or value >= source_count for value in indices):
            raise ValueError("Source skeleton index out of range")
        if seen_coordinates.intersection(coordinates) or any(
                value < 0 or value >= finite_dimension for value in coordinates):
            raise ValueError("Finite frame coordinates overlap or are out of range")
        seen_source.update(indices)
        seen_coordinates.update(coordinates)
        basis = [int(value) for value in block["minor_rows"]]
        if len(basis) != dimension or len(set(basis)) != dimension:
            raise ValueError("Incomplete source skeleton minor")
        if any(value < 0 or value >= len(indices) for value in basis):
            raise ValueError("Source skeleton minor row out of range")
        free = sorted(set(range(len(indices))) - set(basis))
        values = source_table[np.ix_(indices, coordinates)]
        outside = sorted(set(range(finite_dimension)) - set(coordinates))
        if outside and np.any(source_table[np.ix_(indices, outside)] % prime):
            raise ValueError("Source frame is not the declared skeleton direct sum")
        square = _matrix(values[basis], prime)
        determinant = int(square.det()) if dimension else 1
        if determinant == 0 or determinant != int(block["determinant"]) % prime:
            raise ValueError("Source skeleton minor does not saturate its character")
        info = {"source_indices": indices, "basis_local_rows": basis,
                "free_local_rows": free, "dimension": dimension,
                "coordinate_offset": offset, "determinant": determinant}
        if free:
            projected = stable_matrix[np.ix_(indices, chosen_columns)].toarray()
            free_values = _matrix(projected[free], prime)
            if dimension:
                # All free-source kernel vectors are e_f - sum_b x_b e_b.
                solved = square.transpose().solve(_matrix(values[free], prime).transpose())
                kernel_images = free_values - solved.transpose() * _matrix(projected[basis], prime)
                assert not any((solved.transpose() * square - _matrix(values[free], prime)).entries())
            else:
                kernel_images = free_values
            image_rows.extend([[int(kernel_images[i, j]) for j in range(rank)]
                               for i in range(len(free))])
            free_source_rows.extend(indices[index] for index in free)
        blocks.append(info)
    if seen_source != set(range(source_count)) or seen_coordinates != set(range(finite_dimension)):
        raise ValueError("Incomplete source or finite coordinate coverage")
    if len(free_source_rows) != source_count - finite_dimension:
        raise ValueError("Incomplete source identity kernel")
    identity_matrix = nmod_mat(len(image_rows), rank,
                              [value for row in image_rows for value in row], prime)
    identity_minor = _minor(identity_matrix, prime)
    finite_minor = _minor(_matrix(finite_image_table, prime), prime)
    upper = rank - finite_minor["rank"] - identity_minor["rank"]
    if upper < 0:
        raise ValueError("Inconsistent differential, frames or completeness certificate")
    return {"schema": "character-saturated-modular-zero-v1", "prime": prime,
        "status": "proved-zero" if upper == 0 else "unresolved",
        "fortuitous_dimension_upper_bound": upper,
        "fortuitous_dimension_claim": 0 if upper == 0 else None,
        "stable_image_rank_over_Q": rank,
        "finite_image_rank_lower_bound": finite_minor["rank"],
        "identity_image_rank_lower_bound": identity_minor["rank"],
        "finite_image_minor": finite_minor, "identity_image_minor": identity_minor,
        "identity_image_free_source_rows": free_source_rows,
        "identity_image_literal_columns": chosen_columns,
        "complete_identity_dimension": source_count - finite_dimension,
        "source_blocks": blocks,
        "rational_identities_reconstructed": 0,
        "positive_dimension_claim": False,
        "proof": "Complete integer-frame character saturation identifies the rational identity kernel; its unit-minor Z_(p) basis reduces onto the full modular kernel. Modular image ranks give lower bounds, hence the displayed upper bound is valid over Q. Only upper bound zero is a completed quotient decision."}
