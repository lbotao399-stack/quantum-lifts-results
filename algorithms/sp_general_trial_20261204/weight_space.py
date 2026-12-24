"""Complete Sp weight spaces, including every non-highest-weight component.

Products and positive symmetry maps require entire predecessor weight
spaces.  Taking the highest weight of each factor separately is not a
complete tensor-product calculation.  This adapter uses the same literal
Taylor letters, symplectic trace conventions and exact finite-colour
quotient as ``NativeSpace``, before imposing any flavour or dotted raising
equation.  No saved dimensions, identities or representatives are inputs.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import math

import numpy as np

from native_space import BASE_PRIME, NativeSpace, blocks, key_of, native, frame_library


def weight_characters(weight, length, rank):
    """Raw invariant character coefficients, with no Weyl subtraction."""
    by_block = Counter()
    by_degree = Counter()
    for content in native.contents(tuple(weight), length):
        counts = Counter(content)
        bosons = tuple(sorted((count for letter, count in counts.items()
                               if not native.is_ferm(letter)), reverse=True))
        fermions = tuple(sorted((count for letter, count in counts.items()
                                 if native.is_ferm(letter)), reverse=True))
        dimension = native.multiplicity_parts(bosons, fermions, rank)
        degree = sum(fermions)
        by_block[degree, blocks.content_skeleton(content)] += dimension
        by_degree[degree] += dimension
    assert all(value >= 0 for value in by_block.values())
    return dict(sorted(by_block.items())), {
        degree: value for degree, value in sorted(by_degree.items()) if value}


def formal_weight_rows(weight, length):
    """Every canonical formal trace monomial, not a chosen ansatz."""
    by_degree = defaultdict(set)
    for content in native.contents(tuple(weight), length):
        for word in native.multitraces_with_content(content):
            sign, value = native.canonical(word)
            if sign:
                by_degree[native.nferm(value)].add(value)
    graded = {degree: [{word: Fraction(1)} for word in sorted(words)]
              for degree, words in sorted(by_degree.items())}
    count = sum(map(len, graded.values()))
    return graded, {
        "full_weight_space": True,
        "formal_trace_words": count,
        "formal_weight_columns": count,
        "raising_equations_imposed": False,
        "all_letter_contents_retained": True,
    }


def full_weight_frame(rows, rank, weight, length, workdir, seed):
    dimensions, character = weight_characters(weight, length, rank)
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        keys = {key_of(word) for word in row}
        assert len(keys) == 1
        groups[next(iter(keys))].append(index)
    assert all(value == 0 or key in groups for key, value in dimensions.items())
    assert not set(groups).difference(dimensions)
    dimension = sum(character.values())
    assert dimension == sum(dimensions.values())
    table = np.zeros((len(rows), dimension), np.int64)
    lib = frame_library(workdir, 2 * rank, BASE_PRIME)
    records, basis, offset = [], [], 0
    for index, (key, source_indices) in enumerate(sorted(groups.items())):
        degree, skeleton = key
        dim = dimensions[key]
        if dim:
            polynomials = [rows[i] for i in source_indices]
            alphabet = sorted({letter for row in polynomials for word in row
                               for trace in word for letter in trace})
            values, block = native.character_frame(
                polynomials, dim, degree, alphabet, rank, BASE_PRIME, lib,
                seed + 104729 * index)
            table[np.ix_(source_indices, range(offset, offset + dim))] = values
            basis.extend(source_indices[i] for i in block["minor_rows"])
        else:
            block = {"rank": rank, "degree": degree, "dimension": 0,
                     "formal_rows": len(source_indices), "minor_rows": [],
                     "determinant": 1, "prime": BASE_PRIME, "samples": [],
                     "alphabet": []}
        block.update(skeleton=skeleton, source_indices=source_indices,
                     coordinate_offset=offset)
        records.append(block)
        offset += dim
    assert offset == dimension and len(basis) == dimension
    determinant = math.prod(block["determinant"] for block in records) % BASE_PRIME
    assert determinant
    return table, {
        "rank": rank, "weight": tuple(weight), "length": length,
        "dimension": dimension, "formal_rows": len(rows),
        "minor_rows": basis, "prime": BASE_PRIME,
        "determinant": determinant, "blocks": records,
        "character_by_fermion_degree": character,
        "all_multigradings_retained": True,
        "full_weight_space": True,
        "raising_equations_imposed": False,
    }


class NativeWeightSpace(NativeSpace):
    """The entire fixed native weight, with inherited exact conversions."""

    full_weight_space = True
    generate_rows = staticmethod(formal_weight_rows)
    frame_builder = staticmethod(full_weight_frame)
