#!/usr/bin/env python3
"""Exact I11 union test, with optional literal validation of its image kernel."""
import argparse
from collections import Counter
import gzip
import json
import math
from pathlib import Path
import pickle
import resource
import time

import relations as original
import identity_features as features
from flint import fmpz_mat, nmod_mat


def vector(row):
    answer = [0] * features.BUCKETS
    for word, coefficient in row.items():
        bucket, sign = features.functional(word)
        answer[bucket] += coefficient * sign
    return answer


def run(work):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    base_path = work / 'pfaffian-identities-Y11-checkpoint.pkl.gz'
    incoming_path = work / 'identity-differential-Y10-checkpoint.pkl.gz'
    outgoing_path = work / 'identity-features-Y11.json'
    base = pickle.loads(gzip.decompress(base_path.read_bytes()))
    incoming = pickle.loads(gzip.decompress(incoming_path.read_bytes()))
    outgoing = json.loads(outgoing_path.read_text())
    assert base['source_pins'] == original.pins()
    assert outgoing['passed'] and outgoing['feature_code_sha256'] == original.sha(features.__file__)
    assert incoming['identity_bank_sha256'] == original.sha(work / 'pfaffian-identities-Y10.json.gz')
    rows = [row for i in sorted(base['blocks']) for row in base['blocks'][i]['rows']]
    base_count = len(rows)
    rows += incoming['images']
    sources = [{'kind': 'I11_pfaffian', 'row': i} for i in range(base_count)]
    sources += [{'kind': 'Q0_I10', 'row': i} for i in range(len(incoming['images']))]
    values, selected, space = [], [], original.RowSpace(original.PRIME)
    for i, row in enumerate(rows):
        values.append(vector(row))
        if space.add({j: value for j, value in enumerate(values[-1]) if value}):
            selected.append(i)
    determinant = int(nmod_mat([[values[i][j] for j in space.pivots]
                               for i in selected], original.PRIME).det())
    assert determinant
    report = {'schema': 'Sp4-I11-full-cochain-union-v1', 'passed': True,
              'weight': original.WEIGHT, 'base_rows': base_count,
              'incoming_closed_rows': len(incoming['images']),
              'identity_character_dimension': 132, 'union_rank_lower_bound': len(selected),
              'union_complete': len(selected) == 132,
              'sources': sources, 'cochain_features': values,
              'cochain_minor': {'prime': original.PRIME, 'rows': selected,
                                'columns': space.pivots, 'determinant': determinant},
              'source_sha256': {str(p.name): original.sha(p)
                               for p in (base_path, incoming_path, outgoing_path)},
              'implementation_sha256': {str(Path(p).relative_to(original.ROOT)): original.sha(p)
                                       for p in (__file__, features.__file__)},
              'original_source_pins': original.pins(),
              'all_cochain_coefficients_used': True, 'feature_injectivity_assumed': False,
              'exact_image_rank_claim': False, 'cohomology_claim': False}
    target = work / 'identity-union-Y11.json'
    original.write_json(target, report)
    original.log('I11_union_rank', rank_lower=len(selected), complete=report['union_complete'],
                 determinant=determinant, cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
    if report['union_complete']:
        image_vectors = [outgoing['rows'][i] if i < base_count else [0] * features.BUCKETS
                         for i in selected]
        matrix = fmpz_mat([[row[j] for row in image_vectors] for j in range(features.BUCKETS)])
        kernel, nullity = matrix.nullspace()
        assert matrix * kernel == fmpz_mat(features.BUCKETS, len(selected))
        report['functional_kernel_dimension'] = nullity
        report['literal_kernel_checks'] = []
        for k in range(nullity):
            if time.process_time_ns() - cpu >= 520_000_000_000:
                break
            coefficients = [int(kernel[j, k]) for j in range(len(selected))]
            divisor = math.gcd(*coefficients)
            coefficients = [value // divisor for value in coefficients]
            combined = Counter()
            for i, coefficient in zip(selected, coefficients):
                if coefficient:
                    for word, value in rows[i].items():
                        combined[word] += coefficient * value
            combined = {word: value for word, value in combined.items() if value}
            image = original.q_literal(combined)
            assert not image, 'A functional kernel was not a literal Q0 kernel.'
            report['literal_kernel_checks'].append({'column': k, 'coefficients': coefficients,
                'source_terms': len(combined), 'literal_Q0_terms': 0})
            original.write_json(target, report)
            original.log('I11_literal_kernel', done=k + 1, total=nullity,
                source_terms=len(combined), cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
        if len(report['literal_kernel_checks']) == nullity:
            report.update({'exact_image_rank_claim': True, 'exact_image_rank': 132 - nullity,
                           'exact_kernel_dimension': nullity})
    report['resources'] = {'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    original.write_json(target, report)
    original.log('I11_union_complete', union_rank=report['union_rank_lower_bound'],
                 exact_image_rank=report.get('exact_image_rank'),
                 cpu_seconds=report['resources']['cpu_ns'] / 1_000_000_000)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    run(args.work)
