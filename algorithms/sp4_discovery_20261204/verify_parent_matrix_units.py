#!/usr/bin/env python3
"""Replay every registered parent step with independent supermatrix units.

The constructor uses super_transport.apply.  This replay uses casimir_omega.unit:
the forward action is E_theta,z and the reverse native action is -E_z,theta.
It compares every coefficient of all eight saved polynomials and recomputes
the source's full literal Q0 image for the complete fortuity-dual pairing.
"""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import time

import ijson

from casimir_omega import unit
from sp3_verify import q_literal


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def word(encoded):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                 for trace in encoded)


def decode(entries):
    answer = {}
    for coefficient, encoded in entries:
        key = word(encoded)
        assert key not in answer
        value = Fraction(coefficient)
        assert value
        answer[key] = value
    return answer


def read_polynomial(path):
    with gzip.open(path, 'rt') as stream:
        return decode(json.loads(line) for line in stream)


def main(directory, quotient, output, casimir=None, construction_receipt=None):
    started = time.monotonic()
    receipt = json.loads((directory / 'parent_transport_receipt.json').read_text())
    pins = json.loads((directory / 'input_pins.json').read_text())
    assert sha256(directory / 'input_pins.json') == receipt['input_pins_sha256']
    for name, pin in pins['raw_source_pins'].items():
        path = ROOT / name
        assert path.stat().st_size == pin['bytes']
        assert sha256(path) == pin['sha256'], name
    for name, pin in pins['input_artifacts'].items():
        original = Path(name)
        if original.name == 'quotient.json.gz':
            path = quotient
        elif original.name == 'receipt.json':
            path = construction_receipt or quotient.parent / 'receipt.json'
        elif 'casimir' in original.name and casimir is not None:
            path = casimir
        else:
            path = original
        assert path.stat().st_size == pin['bytes']
        assert sha256(path) == pin['sha256'], name
    for pin in receipt['full_polynomials'].values():
        path = directory / pin['path']
        assert path.stat().st_size == pin['bytes']
        assert sha256(path) == pin['sha256'], path.name
    with gzip.open(quotient, 'rb') as stream:
        representatives = [decode(entries) for entries in
                           ijson.items(stream, 'representatives.item')]
    assert len(representatives) == 1
    source = representatives[0]
    assert source == read_polynomial(directory / receipt['full_polynomials']['source_omega']['path'])
    row, stages = source, []
    order = receipt['registered_forward_order']
    assert order == [[1, 0], [1, 1], [2, 0], [2, 1]]
    for number, (flavour, dotted) in enumerate(order, 1):
        row = unit(row, flavour + 2, dotted)
        saved = read_polynomial(directory / receipt['full_polynomials'][f'forward_{number}']['path'])
        assert row == saved, number
        stages.append({'step': number, 'matrix_unit': [flavour + 2, dotted],
                       'coefficient': 1, 'complete_terms_compared': len(row)})
        print('independent_parent_step', number, len(row),
              round(time.monotonic() - started, 3), flush=True)
    parent_terms = len(row)
    for number, (flavour, dotted) in enumerate(reversed(order), 5):
        row = {key: -value for key, value in unit(row, dotted, flavour + 2).items()}
        saved = read_polynomial(directory / receipt['full_polynomials'][f'reverse_{number}']['path'])
        assert row == saved, number
        stages.append({'step': number, 'matrix_unit': [dotted, flavour + 2],
                       'coefficient': -1, 'complete_terms_compared': len(row)})
        print('independent_parent_step', number, len(row),
              round(time.monotonic() - started, 3), flush=True)
    assert row == {key: 72 * value for key, value in source.items()}
    with gzip.open(quotient, 'rt') as stream:
        quotient_data = json.load(stream)
    coordinates = [word(encoded) for encoded in quotient_data['detector_coordinate_words']]
    assert len(quotient_data['detectors']) == 1
    detector = {coordinates[int(index)]: Fraction(value)
                for index, value in quotient_data['detectors'][0]['coefficients']}
    image = q_literal(source)
    pairing = sum(detector.get(key, 0) * value for key, value in image.items())
    assert pairing == 1
    assert Fraction(receipt['return_detector_pairing']) == 72 * pairing
    result = {
        'passed': True, 'all_input_hashes_checked': True,
        'source_omega_terms': len(source), 'parent_terms': parent_terms,
        'stages': stages, 'literal_return_coefficient': '72',
        'complete_return_polynomial_compared': True,
        'independent_action': 'casimir_omega.unit; A=E_theta,z; B=-E_z,theta',
        'constructor_action': 'super_transport.apply, not called here',
        'full_source_Q0_recomputed_by': 'sp3_verify.q_literal',
        'full_source_Q0_terms': len(image),
        'complete_detector_coordinates': len(detector),
        'source_detector_pairing': str(pairing), 'return_detector_pairing': str(72 * pairing),
        'parent_closure': 'Follows from the exact native odd chain-map identities and preservation of finite trace identities; the full parent differential is not expanded.',
        'parent_highest_scope': 'Highest as a cohomology class in the separately certified Casimir -37 module; not a claim of literal cochain highest equations.',
        'quotient_sha256': sha256(quotient),
        'transport_receipt_sha256': sha256(directory / 'parent_transport_receipt.json'),
        'code_sha256': sha256(Path(__file__)),
        'seconds': round(time.monotonic() - started, 3),
    }
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: result[key] for key in
                      ('passed', 'parent_terms', 'literal_return_coefficient', 'seconds')}),
          flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--quotient', type=Path, required=True)
    parser.add_argument('--casimir', type=Path,
                        help='Portable location of the unchanged pinned Casimir receipt.')
    parser.add_argument('--construction-receipt', type=Path,
                        help='Portable location of the unchanged original construction receipt; defaults beside --quotient.')
    parser.add_argument('--out', type=Path, required=True)
    options = parser.parse_args()
    assert __debug__
    main(options.directory, options.quotient, options.out,
         options.casimir, options.construction_receipt)
