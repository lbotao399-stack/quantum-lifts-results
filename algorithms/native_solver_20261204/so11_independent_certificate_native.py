#!/usr/bin/env python3
"""Complete independent SO11 replay with the exact original-DP native backend.

The scientific checks are identical to so11_independent_certificate.py.
Only the ORIGINAL ordered trace-log recurrence is compiled. The production
marked cyclic-tiling algorithm is never installed in the verifier.
"""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--certificate', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions are required')

    started = time.monotonic_ns()
    here = Path(__file__).resolve().parent
    names = ('so11_independent_certificate_native.py',
             'so11_independent_certificate.py', 'so11_independent_algebra.py',
             'so11_pfaffian_native.py', 'so11_pfaffian_native.cpp')
    before = {name: sha256((here / name).read_bytes()).hexdigest() for name in names}

    from so11 import setup
    setup(args.sources)
    import mixed_incoming  # Initialize the pinned native runtime.
    import so11_pfaffian_native as native
    from so11_independent_certificate import compact, verify

    record = native.install(args.output.parent / 'independent-original-dp')
    try:
        result = verify(args.certificate, args.output)
    finally:
        native.restore(record)
    assert all(sha256((here / name).read_bytes()).hexdigest() == value
               for name, value in before.items()), 'Verifier source changed during the complete run'

    result['checker_without_compile_wall_ns'] = result['wall_ns']
    result['wall_ns'] = time.monotonic_ns() - started
    result['native_original_DP'] = {
        key: value for key, value in record.items()
        if key not in ('original_raw', 'original_clear')
    }
    result['native_original_DP']['statistics'] = dict(native.STATS)
    result['native_original_DP']['binary_sha256'] = sha256(
        (args.output.parent / 'independent-original-dp' / 'independent_pfaffian_raw.so').read_bytes()
    ).hexdigest()
    result['native_original_DP']['compile_included'] = True
    result['native_original_DP']['complete_checker_coverage_unchanged'] = True
    result['native_original_DP']['source_pins_at_start_and_end'] = before
    result['native_original_DP']['algorithm_distinction'] = (
        'Original ordered presentations, auxiliary matrix start/end states, '
        'explicit path count and exact 1/(2*count) trace-log coefficient; '
        'no marked-cyclic tiling or production inverse homotopy is used.'
    )
    args.output.write_bytes(compact(result))
    print(json.dumps({'status': result['status'], 'wall_ns': result['wall_ns'],
                      'complete_original_source_coefficients': result['source_orbits'],
                      'third_coordinate': result['third_coordinate'],
                      'receipt_sha256': sha256(args.output.read_bytes()).hexdigest()},
                     sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
