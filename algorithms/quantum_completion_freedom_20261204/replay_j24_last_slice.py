"""Regenerate the final homogeneous correction slice over pinned native input.

Restore the source tree from algorithms/quantum_ring_strict_audit_20261204
using that directory's restore_sources.py, then pass its certificate_audit/repo
as --source-root. This program checks every imported repository module against
the immutable source manifest before reporting a result.

Dependencies: numpy, scipy, python-flint, C++17 compiler.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import math
import os
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--source-manifest', type=Path, required=True)
    parser.add_argument('--work', type=Path, default=Path('.native_last_slice_work'))
    parser.add_argument('--first-correction', action='store_true', help='Replay the preceding 4678-dimensional slice instead.')
    parser.add_argument('--verify-only', action='store_true', help='Rebuild only exported compact minor witnesses, with no basis or rank search.')
    args = parser.parse_args()
    source = args.source_root.resolve()
    manifest = json.loads(args.source_manifest.read_text())
    assert manifest['source_commit'] == '9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9'
    records = {r['path']: r for r in manifest['files']}
    for path, record in records.items():
        local = source / path
        assert local.is_file() and hashlib.sha256(local.read_bytes()).hexdigest() == record['sha256'], path
    for directory in sorted({str((source / path).parent) for path in records if path.endswith('.py')}):
        sys.path.append(directory)
    os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    import numpy as np
    from flint import nmod_mat
    import mixed_incoming as m
    from trace_descent import dimensions, highest_weights, settings
    from dual_charge_bands import coordinates
    settings()
    started = time.monotonic()
    args.work.mkdir(parents=True, exist_ok=True)
    library = m.library(args.work, 6, m.P)
    weight = (2, 2, 4, 1, 1) if args.first_correction else (3, 3, 3, 0, 0)
    middle_length = 8 if args.first_correction else 7
    prefix = 'j24_first_correction' if args.first_correction else 'j24_last_slice'
    expected_dimensions = {2: 2169, 4: 2342, 6: 167} if args.first_correction else {4: 476}
    expected_ranks = (2591, 1958) if args.first_correction else (267, 209)
    middle_dimension = dimensions(weight, middle_length, 6, 'Sp')
    assert middle_dimension == expected_dimensions
    receipts = []
    if args.verify_only:
        from collections import Counter
        for source_length, expected_rank in zip((middle_length - 1, middle_length), expected_ranks):
            path = Path(__file__).resolve().parent / f'{prefix}_minor_{source_length}.json.gz'
            witness = json.loads(gzip.decompress(path.read_bytes()))
            assert witness['rank'] == expected_rank and witness['source_length'] == source_length
            assert witness['native_weight'] == list(weight)
            rows = [{m.decode(word): int(c) for c, word in row} for row in witness['source_polynomials']]
            for row in rows:
                for axis in (1, 2, 3):
                    raised = Counter()
                    for word, coefficient in row.items():
                        letters = [letter for trace in word for letter in trace]
                        assert len(letters) == source_length
                        assert tuple([sum(l[i] for l in letters) for i in (0, 1)] +
                                     [sum(i in l[2] for l in letters) for i in range(3)]) == weight
                        for target, n in m.raise_word(word, axis).items():
                            raised[target] += coefficient * n
                    assert not any(raised.values())
            images = [m.q(row) for row in rows]
            assert all(not m.q(row) for row in images)
            alphabet = [tuple([letter[0], letter[1], tuple(letter[2])]) for letter in witness['alphabet']]
            wanted, offset, pieces = set(witness['columns']), 0, []
            for record in witness['sample_records']:
                samples = []
                for points, seed, columns in record['samples']:
                    chosen = [column for i, column in enumerate(columns) if offset + i in wanted]
                    offset += len(columns)
                    if chosen:
                        samples.append((points, seed, chosen))
                if samples:
                    pieces.append(coordinates(images, record['degree'], alphabet, samples, 6, 'Sp', library, 2))
            matrix = np.column_stack(pieces)
            assert matrix.shape == (expected_rank, expected_rank)
            determinant = int(nmod_mat(matrix.tolist(), m.P).det())
            matrix_hash = hashlib.sha256(matrix.astype('<u4').tobytes()).hexdigest()
            assert determinant == witness['determinant'] != 0
            assert matrix_hash == witness['minor_sha256']
            receipts.append({'source_length': source_length, 'rank_lower_bound': expected_rank,
                             'determinant': determinant, 'matrix_sha256': matrix_hash,
                             'integer_highest_weight_inputs_verified': True,
                             'exact_Q0_squared_verified': True,
                             'witness_sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
            print(f'No-solve replay passed: rank {expected_rank}, determinant {determinant}', flush=True)
        result = {'source_commit': manifest['source_commit'], 'native_weight': weight,
                  'fresh_character_dimensions': middle_dimension, 'ranks': receipts,
                  'rational_cohomology_upper_bound': sum(middle_dimension.values()) - sum(expected_ranks),
                  'elapsed_seconds': time.monotonic() - started}
        (Path(__file__).resolve().parent / f'{prefix}_compact_replay.json').write_text(json.dumps(result, indent=2) + '\n')
        return
    for source_length, expected_rank in zip((middle_length - 1, middle_length), expected_ranks):
        by_degree = highest_weights(weight, source_length)
        rows = [row for d in sorted(by_degree) for row in by_degree[d]]
        images = [m.q(row) for row in rows]
        assert all(not m.q(row) for row in images)
        target_dimensions = dimensions(weight, source_length + 1, 6, 'Sp')
        alphabet = sorted({letter for image in images for word in image for trace in word for letter in trace})
        sample_records, matrices = [], []
        for degree, dimension in target_dimensions.items():
            points = math.ceil((dimension + 12) / (degree + 1))
            samples = [
                (min(8, points - i), 202612040 + 101 * source_length + 6151 * i,
                 list(range(min(8, points - i) * (degree + 1))))
                for i in range(0, points, 8)
            ]
            matrix = coordinates(images, degree, alphabet, samples, 6, 'Sp', library, 2)
            matrices.append(matrix)
            sample_records.append({'degree': degree, 'samples': samples})
        matrix = np.column_stack(matrices)
        minor = m.minor(matrix, m.P)
        assert minor['rank'] == expected_rank
        selected = matrix[np.ix_(minor['rows'], minor['columns'])]
        witness = {
            'source_length': source_length, 'native_weight': weight,
            'source_polynomials': [
                [[int(c), m.encode(w)] for w, c in sorted(rows[i].items())]
                for i in minor['rows']
            ],
            'prime': m.P,
            'alphabet': alphabet, 'sample_records': sample_records, **minor,
        }
        witness_path = Path(__file__).resolve().parent / f'{prefix}_minor_{source_length}.json.gz'
        witness_path.write_bytes(gzip.compress(json.dumps(witness, separators=(',', ':')).encode(), mtime=0))
        receipts.append({
            'source_length': source_length, 'target_length': source_length + 1,
            'source_formal_highest_weight_rows': len(rows),
            'target_character_dimensions': target_dimensions,
            'selected_integral_input_count': expected_rank,
            'exact_q0_squared_residuals_zero': True,
            'sample_records': sample_records, **minor,
            'witness_file': witness_path.name,
            'witness_sha256': hashlib.sha256(witness_path.read_bytes()).hexdigest(),
        })
        print(f'Fresh finite-colour rank lower bound {expected_rank}, determinant {minor["determinant"]}', flush=True)
    used = set()
    for module in list(sys.modules.values()):
        filename = getattr(module, '__file__', None)
        if filename is None:
            continue
        path = Path(filename).resolve()
        if path.is_relative_to(source):
            relative = str(path.relative_to(source))
            assert relative in records, relative
            assert hashlib.sha256(path.read_bytes()).hexdigest() == records[relative]['sha256']
            used.add(relative)
    cpp = str((m.RT / 'trace_frame_bmn_rank_threadsafe_v1.cpp').relative_to(source))
    assert cpp in records
    used.add(cpp)
    receipt = {
        'source_repository': manifest['repository'], 'source_commit': manifest['source_commit'],
        'native_weight': weight, 'length': middle_length,
        'rational_cochain_dimension': sum(middle_dimension.values()),
        'fresh_rational_rank_lower_bounds': list(expected_ranks),
        'rational_cohomology_upper_bound': sum(middle_dimension.values()) - sum(expected_ranks),
        'ranks': receipts,
        'verified_native_inputs': [records[path] for path in sorted(used)],
        'elapsed_seconds': time.monotonic() - started,
    }
    target = Path(__file__).resolve().parent / f'{prefix}_receipt.json'
    target.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({k: v for k, v in receipt.items() if k not in ('ranks', 'verified_native_inputs')}, indent=2))


if __name__ == '__main__':
    main()
