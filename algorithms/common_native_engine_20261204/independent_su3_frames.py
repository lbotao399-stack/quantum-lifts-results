#!/usr/bin/env python3
"""Reconstruct every SU3 frame-minor entry with the independent evaluator.

The construction uses integer_frame.cpp.  This verifier uses the separately
published NumPy exterior-matrix implementation in independent_verify.py,
which imports no construction algebra, map or frame code.  Every selected
native basis polynomial and every selected coordinate of all 54 minors is
evaluated again; polynomial combinations use unbounded Python integers.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import resource
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[0] / 'su3_generator_20261124'
sys.path.insert(0, str(SOURCE))
import independent_verify as alternate


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificate', type=Path, default=SOURCE / 'certificate')
    parser.add_argument('--output', type=Path, default=HERE / 'SU3-independent-frames.json')
    args = parser.parse_args()
    start = time.monotonic()
    basis = alternate.load(args.certificate / 'basis.json.gz')
    frames = alternate.load(args.certificate / 'frames.json.gz')
    algebra = alternate.Algebra(basis['letters'])
    words = [tuple(tuple(trace) for trace in word) for word in basis['words']]
    records = []
    for length in ('6', '7', '8'):
        for number, block in enumerate(frames[length]):
            selected = [basis['cochains'][length][block['indices'][i]] for i in block['basis_rows']]
            required_words = sorted({word for row in selected for word, numerator, denominator in row})
            assert len(selected) == len(block['columns'])
            values = alternate.evaluate_words([words[i] for i in required_words], block, algebra)
            indices = {word: i for i, word in enumerate(required_words)}
            checked = 0
            maximum_integer_bits = 0
            for i, polynomial in enumerate(selected):
                denominator = math.lcm(*(d for word, n, d in polynomial))
                assert math.gcd(denominator, block['prime']) == 1
                result = np.zeros(len(block['columns']), dtype=object)
                for word, numerator, divisor in polynomial:
                    coefficient = numerator * (denominator // divisor)
                    result += coefficient * values[indices[word]].astype(object)
                maximum_integer_bits = max(maximum_integer_bits, max((abs(int(value)).bit_length() for value in result), default=0))
                exact_numerators = [int(value) for value in result]
                assert exact_numerators == [denominator * entry for entry in block['minor'][i]], (length, number, i)
                checked += len(exact_numerators)
            record = dict(length=int(length), frame=number, native_basis_polynomials=len(selected),
                          independent_trace_words=len(required_words), all_minor_entries_reconstructed=checked,
                          largest_integer_coefficient_bit_length=maximum_integer_bits,
                          prime=block['prime'], seconds=time.monotonic() - start)
            records.append(record)
            print(json.dumps(record), flush=True)
    assert len(records) == 54
    assert sum(row['all_minor_entries_reconstructed'] for row in records) == 873523
    result = dict(status='passed', entire_registered_SU3_import=True, frames=records,
                  complete_frames_reconstructed=len(records),
                  all_minor_entries_reconstructed=sum(row['all_minor_entries_reconstructed'] for row in records),
                  all_native_basis_polynomials=sum(row['native_basis_polynomials'] for row in records),
                  independent_native_evaluation=True,
                  independent_from='integer_frame.cpp and its Python construction/frame wrappers',
                  shared_inputs='Native trace polynomials, matrix realization, bounded random-matrix specification and selected row/column IDs.',
                  coefficient_arithmetic='Exact bounded integer word evaluation and unbounded Python integer polynomial combinations; denominator-cleared equality for every signed integer minor entry.',
                  source_sha256={'independent_review_driver': sha(__file__),
                                 'independent_evaluator': sha(SOURCE / 'independent_verify.py'),
                                 'construction_evaluator': sha(SOURCE / 'integer_frame.cpp'),
                                 'basis.json.gz': sha(args.certificate / 'basis.json.gz'),
                                 'frames.json.gz': sha(args.certificate / 'frames.json.gz')},
                  maximum_resident_set_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  seconds=time.monotonic() - start)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'frames'}), flush=True)


if __name__ == '__main__':
    main()
