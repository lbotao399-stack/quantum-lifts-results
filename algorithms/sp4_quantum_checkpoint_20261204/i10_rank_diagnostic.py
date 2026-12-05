#!/usr/bin/env python3
"""Exact complete-I10 differential diagnostic with the native export schema.

The old CLI reader reverses native.export_rows' coefficient/word pair.
This adapter reads the documented existing order, retains every native
coefficient, and checks exact image dependencies over the integers.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = HERE.parent / 'sp4_incoming_20261204'
sys.path.insert(0, str(OLD))
import relations as original


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def kernel(matrix):
    rows = [[Fraction(x) for x in row] for row in matrix]
    pivots = []
    for column in range(len(rows)):
        pivot = next((r for r in range(len(pivots), len(rows)) if rows[r][column]), None)
        if pivot is None:
            continue
        r = len(pivots)
        rows[r], rows[pivot] = rows[pivot], rows[r]
        divisor = rows[r][column]
        rows[r] = [value / divisor for value in rows[r]]
        for other in range(len(rows)):
            if other != r and rows[other][column]:
                factor = rows[other][column]
                rows[other] = [a - factor * b for a, b in zip(rows[other], rows[r])]
        pivots.append(column)
    free = [column for column in range(len(rows)) if column not in pivots]
    result = []
    for column in free:
        vector = [Fraction(0)] * len(rows)
        vector[column] = 1
        for r, pivot in enumerate(pivots):
            vector[pivot] = -rows[r][column]
        denominator = math.lcm(*(value.denominator for value in vector))
        result.append([int(value * denominator) for value in vector])
    return pivots, free, result


def main(work, output):
    started, wall = time.process_time_ns(), time.monotonic_ns()
    plan = json.loads((HERE / 'i10-diagnostic-plan.json').read_text())
    assert plan['diagnostic_sha256'] == sha(__file__)
    for path, digest in plan['source_pins'].items():
        assert sha(ROOT / path) == digest
    source = work / 'pfaffian-identities-Y10.json.gz'
    data = json.loads(gzip.decompress(source.read_bytes()))
    assert data['passed'] and data['source_pins'] == original.pins()
    assert data['length'] == 10 and data['rank'] == 4
    assert tuple(data['weight']) == (0, 0, 8, 3, 3)
    assert data['formal_dimension'] - data['native_dimension'] == data['generated_relation_dimension'] == 16
    rows = [{original.native.decoded(word): int(coefficient) for coefficient, word in row}
            for row in data['relations']]
    assert len(rows) == 16
    images, selected = [], []
    space = original.RowSpace(original.PRIME)
    for index, row in enumerate(rows):
        image = original.q_literal(row)
        assert not original.q_literal(image)
        images.append(image)
        if space.add(image):
            selected.append(index)
    minor = original.minor(images, selected, space.pivots)
    gram = [[0] * 16 for _ in range(16)]
    for i in range(16):
        for j in range(i, 16):
            left, right = images[i], images[j]
            if len(left) > len(right):
                left, right = right, left
            gram[i][j] = gram[j][i] = sum(value * right.get(word, 0) for word, value in left.items())
    pivots, free, dependencies = kernel(gram)
    assert len(pivots) == len(selected)
    for vector in dependencies:
        full_image = Counter()
        for coefficient, image in zip(vector, images):
            for word, value in image.items():
                full_image[word] += coefficient * value
        assert not any(full_image.values())
    assert 16 - len(dependencies) == len(selected)
    result = {'schema': 'exact-complete-Sp4-I10-native-differential-v1', 'passed': True,
              'source_sha256': sha(source), 'source_pins': original.pins(),
              'diagnostic_sha256': sha(__file__),
              'plan_sha256': sha(HERE / 'i10-diagnostic-plan.json'),
              'length': 10, 'weight_dotted_first': [0, 0, 8, 3, 3],
              'complete_source_dimension': 16, 'exact_rational_rank': len(selected),
              'complete_source_terms': sum(map(len, rows)),
              'complete_image_terms': sum(map(len, images)),
              'full_literal_nilpotence_checked': True,
              'native_word_minor': minor,
              'exact_coordinate_gram': [[str(value) for value in row] for row in gram],
              'kernel_free_columns': free,
              'exact_integer_image_dependencies': [[str(value) for value in vector] for vector in dependencies],
              'upper_bound_proof': 'Every displayed dependency was checked in every full native image coordinate over the integers. Their free-coordinate block is diagonal with nonzero diagonal, so they are independent. The native-word minor supplies the matching characteristic-zero lower bound.',
              'bound_on_Q0_I11_rank_from_nilpotence': 132 - len(selected),
              'cpu_ns': time.process_time_ns() - started,
              'wall_ns': time.monotonic_ns() - wall,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'scope': 'Complete I10 image rank only; neither the I11 image rank nor finite incoming cohomology is decided by this diagnostic.'}
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ['passed', 'exact_rational_rank', 'complete_source_terms', 'complete_image_terms', 'bound_on_Q0_I11_rank_from_nilpotence', 'cpu_ns', 'peak_rss_kib']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, default=HERE / 'work/i10')
    parser.add_argument('--out', type=Path, default=HERE / 'i10-differential.json')
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (120, 130))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    main(args.work, args.out)
