#!/usr/bin/env python3
"""Independently replay every column of a decisive predecessor minor.

This uses the separately written literal Taylor splitter and supermatrix
units, not the construction's Q wrapper or suspended transport wrapper.
Finite-colour provenance is a separate required certificate; this verifies
the actual complete formal images, highest equations, and nonzero minor.
"""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import time

from casimir_omega import unit
from descendant_relations import native
from sp3_verify import q_literal
from flint import fmpq, fmpq_mat


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(row):
    return {native.decoded(word): Fraction(coefficient) for coefficient, word in row}


def main(path, output):
    start = time.monotonic()
    data = read(path)
    certificate = data['rank_certificate']
    selected = certificate['source_columns']
    coordinates = [native.decoded(word) for word in certificate['coordinate_words']]
    operators = [(2, 3), (3, 4), (0, 1)] + [(i, j) for i in (2, 3, 4) for j in (0, 1)]
    images = []
    for index in selected:
        row = decode(data['rows'][index])
        for i, j in operators:
            assert not unit(row, i, j), (index, i, j)
        image = q_literal(row)
        assert image == decode(data['images'][index]), index
        images.append(image)
        print('independent_predecessor_column', data['kind'], index, len(row), len(image),
              round(time.monotonic() - start, 3), flush=True)
    matrix = fmpq_mat([[fmpq(Fraction(image.get(word, 0)).numerator,
                              Fraction(image.get(word, 0)).denominator)
                        for image in images] for word in coordinates])
    determinant = matrix.det()
    assert determinant
    numerator, denominator = int(determinant.numerator), int(determinant.denominator)
    residue = numerator * pow(denominator, -1, certificate['prime']) % certificate['prime']
    assert residue == certificate['determinant']
    receipt = {'passed': True, 'kind': data['kind'], 'decisive_columns': selected,
               'complete_literal_Q_images_recomputed': len(images),
               'all_nine_independent_highest_equations_per_column': True,
               'rational_minor_determinant': str(determinant),
               'prime': certificate['prime'], 'minor_mod_prime': residue,
               'rank_lower_bound': len(selected),
               'input_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
               'independent_splitter': 'sp3_verify.q_literal',
               'independent_highest_action': 'casimir_omega.unit',
               'finite_identity_provenance_required_separately': True,
               'prior_implementation_failure': 'Initial full-column replay passed, then the determinant wrapper rejected fractions.Fraction values; explicit numerator/denominator conversion fixes only that python-flint interface.',
               'seconds': round(time.monotonic() - start, 3),
               'code_sha256': native.sha256(__file__)}
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(receipt, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--highest', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    assert __debug__
    main(args.highest, args.out)
