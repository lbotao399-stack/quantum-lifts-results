#!/usr/bin/env python3
"""Replay the exact 8+1 and 10+3 terminal-identity saturation matrices.

Independent native Q, highest-weight, finite-identity and recipe checks
are separate certificates.  This combines their actual polynomials and
the complete character bounds without a finite Cartan-isomorphism claim.
"""
from fractions import Fraction
import argparse
import gzip
import json
from pathlib import Path
import time

import ijson
from flint import fmpz_mat
import descendant_relations as dr
from cubic_relation_witness import cartan_coefficient
from translation_stable_witness import cartan_coefficient as cartan_one_odd


def image_minor(path):
    with gzip.open(path, 'rb') as stream:
        certificate = next(ijson.items(stream, 'rank_certificate'))
    columns = [int(value) for value in certificate['source_columns']]
    coordinates = [dr.native.decoded(value) for value in certificate['coordinate_words']]
    matrix = [[0] * len(columns) for _ in coordinates]
    coordinate_lookup = {word: i for i, word in enumerate(coordinates)}
    column_lookup = {value: i for i, value in enumerate(columns)}
    with gzip.open(path, 'rb') as stream:
        for index, image in enumerate(ijson.items(stream, 'images.item')):
            if index not in column_lookup:
                continue
            for coefficient, encoded in image:
                word = dr.native.decoded(encoded)
                if word in coordinate_lookup:
                    value = Fraction(coefficient)
                    assert value.denominator == 1
                    matrix[coordinate_lookup[word]][column_lookup[index]] = int(value)
    determinant = int(fmpz_mat(matrix).det())
    assert determinant and determinant % int(certificate['prime']) == int(certificate['determinant'])
    return {'rank_lower_bound': len(columns), 'matrix': matrix, 'exact_determinant': determinant,
            'prime': int(certificate['prime']), 'modular_determinant': int(certificate['determinant'])}


def verify(directory, output):
    start = time.monotonic()
    inventory = dr.read(directory / 'representation-inventory.json')
    bounds = {tuple(row['coordinate_shape']): row['terminal_relation_multiplicity']
              for row in inventory['all_supertranslation_predecessor_GL_shapes']}
    a_minor = image_minor(directory / 'a/highest.json.gz')
    b_minor = image_minor(directory / 'b/highest.json.gz')
    a_row = dr.decode(dr.read(directory / 'stable_a/polynomial.json.gz')['polynomial'])
    a_pairing = cartan_one_odd(a_row, 6, 12461)
    assert a_pairing == -4339200
    six = dr.decode(dr.read(directory / 'stable_b/polynomial.json.gz')['polynomial'])
    cubics = dr.read(directory / 'cubic_b/polynomials.json.gz')
    rows = [six] + [dr.decode(cubics['rows'][i]) for i in (1, 2)]
    six_coordinate = dr.native.decoded(dr.read(directory / 'stable_b/receipt.json')['detector_word'])
    matrix = [[int(row.get(six_coordinate, 0)) for row in rows]] + [
        [cartan_coefficient(row, 6, seed) for row in rows] for seed in (56311, 56321)]
    determinant = int(fmpz_mat(matrix).det())
    assert determinant == -212726807662952448
    assert [max(map(len, row)) for row in rows] == [6, 5, 5]
    assert a_minor['rank_lower_bound'] + 1 == bounds[(4, 3, 1, 1, 1, 1, 1)] == 9
    assert b_minor['rank_lower_bound'] + 3 == bounds[(4, 4, 1, 1, 1, 1)] == 13
    receipt = {'passed': True, 'scope': 'Complete two-module native supertranslation predecessor quotient',
               'a': {'identity_differential_minor': a_minor, 'stable_separator_pairing': a_pairing,
                     'terminal_dimension': 9, 'fortuitous_predecessor_dimension': 0},
               'b': {'identity_differential_minor': b_minor, 'stable_separator_matrix': matrix,
                     'stable_separator_determinant': determinant, 'terminal_dimension': 13,
                     'fortuitous_predecessor_dimension': 0,
                     'combined_thirteen_functional_determinant': b_minor['exact_determinant'] * determinant},
               'boundary_annihilation': [
                   'Every length-eleven source has at most five nonzero traces; Q0 preserves trace count.',
                   'Every native generating-letter differential is a graded commutator, so every Q0 image vanishes on supercommuting Cartan matrices.'],
               'all_five_translation_generators_covered_by_complete_Pieri_inventory': True,
               'finite_Cartan_restriction_isomorphism_assumed': False,
               'input_sha256': {str(path.relative_to(directory)): dr.native.sha256(path) for path in [
                   directory / 'a/highest.json.gz', directory / 'b/highest.json.gz',
                   directory / 'stable_a/polynomial.json.gz', directory / 'stable_b/polynomial.json.gz',
                   directory / 'cubic_b/polynomials.json.gz', directory / 'representation-inventory.json']},
               'independent_finite_identity_highest_and_Q_provenance_required_separately': True,
               'code_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'passed': True, 'a_rank': a_minor['rank_lower_bound'],
                      'b_rank': b_minor['rank_lower_bound'], 'b_stable_determinant': determinant,
                      'b_combined_determinant': b_minor['exact_determinant'] * determinant,
                      'seconds': time.monotonic() - start}, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    verify(args.directory, args.output)
