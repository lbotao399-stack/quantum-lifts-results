#!/usr/bin/env python3
"""Replay finite-identity transport and exact saved linear combinations.

The original bounded-CRT finite-colour evaluations remain a separate
certificate.  This verifier pins those inputs and recomputes every
transport used in the decisive a-predecessor columns, including the
complete formal output and the unchanged native coefficient conventions.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

import descendant_relations as dr


def verify_a(directory, output):
    start = time.monotonic()
    highest = dr.read(directory / 'highest.json.gz')
    transported = dr.read(directory / 'transported.json.gz')
    selected = highest['rank_certificate']['source_columns']
    used = sorted({i for column in selected for i, value in enumerate(highest['recipes'][column]) if value})
    inputs, actual, hashes = {}, {}, {}
    for i in used:
        provenance = transported['provenance'][i]
        basename = Path(provenance['input']).name
        path = directory / 'identity_inputs' / basename
        if basename not in inputs:
            hashes[basename] = hashlib.sha256(path.read_bytes()).hexdigest()
            assert hashes[basename] == provenance['input_sha256']
            inputs[basename] = dr.read(path)
            proof = inputs[basename]['proof']
            assert proof['passed'] and proof['crt_modulus'] > 2 * proof['integer_absolute_bound']
        row = dr.decode(inputs[basename]['polynomials'][provenance['row']])
        actual[i] = dr.transport_row(row, 'a')
        assert actual[i] == dr.decode(transported['rows'][i]), i
    for column in selected:
        recipe = highest['recipes'][column]
        value = dr.integral(dr.combine([actual[i] for i in used], [recipe[i] for i in used]))
        assert value == dr.decode(highest['rows'][column]), column
    receipt = {'passed': True, 'kind': 'a', 'decisive_columns': selected,
               'complete_transported_input_rows_recomputed': len(used),
               'complete_final_highest_polynomials_reconstructed': len(selected),
               'identity_input_sha256': hashes,
               'requires_original_native_bounded_CRT_validation_separately': True,
               'finite_ideal_preservation': 'Linear homogeneous adjoint substitutions and the registered linear GL actions.',
               'highest_sha256': dr.native.sha256(directory / 'highest.json.gz'),
               'transported_sha256': dr.native.sha256(directory / 'transported.json.gz'),
               'code_sha256': dr.native.sha256(__file__), 'seconds': time.monotonic() - start}
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    verify_a(args.directory, args.output)
