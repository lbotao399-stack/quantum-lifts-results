"""Independent integer forward-dual checks of all-literal Albert networks."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import ctypes
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import random
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NATIVE = ROOT / 'algorithms/f4_resume_20261204/native26.json.gz'
BANK = ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rational_corners():
    """Sparse Fraction contractions, independent of the producer's dense BLAS."""
    native = json.loads(gzip.decompress(NATIVE.read_bytes()))
    cubic = json.loads((BANK / 'cubic.json').read_text())['cubic']
    metric = [[Fraction(0) for _ in range(26)] for _ in range(26)]
    for i, j, value in native['form']:
        metric[i][j] = Fraction(value)
    rows = [row[:] + [Fraction(i == j) for j in range(26)] for i, row in enumerate(metric)]
    for j in range(26):
        pivot = next(i for i in range(j, 26) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        value = rows[j][j]
        rows[j] = [a / value for a in rows[j]]
        for i in range(26):
            if i != j and rows[i][j]:
                value = rows[i][j]
                rows[i] = [a - value * b for a, b in zip(rows[i], rows[j])]
    inverse = [row[26:] for row in rows]
    assert all(sum(metric[i][k] * inverse[k][j] for k in range(26)) == (i == j)
               for i in range(26) for j in range(26))
    by_first = defaultdict(list)
    for i, j, k, value in cubic:
        by_first[i].append((j, k, Fraction(value)))
    lower = defaultdict(Fraction)
    for a, b, m, value in cubic:
        for n in range(26):
            if inverse[m][n]:
                for c, d, right in by_first[n]:
                    lower[a, b, c, d] += Fraction(value) * inverse[m][n] * right
    lower = {key: value for key, value in lower.items() if value}
    upper = lower
    for axis in range(4):
        raised = defaultdict(Fraction)
        for indices, value in upper.items():
            for new in range(26):
                factor = inverse[new][indices[axis]]
                if factor:
                    target = indices[:axis] + (new,) + indices[axis + 1:]
                    raised[target] += value * factor
        upper = {key: value for key, value in raised.items() if value}
    return native, lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--candidate', type=int, choices=(0, 17), required=True)
    parser.add_argument('--prime', type=int, choices=(1009, 1013), required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (50, 55))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    registration = json.loads((HERE / 'REGISTRATION.json').read_text())
    for path, expected in registration['sha256'].items():
        assert sha(ROOT / path) == expected, path
    report = {'schema': 'f4-native-forward-dual-control-v1', 'passed': False,
              'candidate_id': args.candidate, 'prime': args.prime,
              'point_seed': 2026120509, 'direction_seed': 2026120510,
              'library_sha256': sha(args.library),
              'registration_sha256': sha(HERE / 'REGISTRATION.json')}
    try:
        import numpy as np
        native, lower, upper = rational_corners()
        p = args.prime
        corners = []
        for sparse in (lower, upper):
            full = np.zeros((26,) * 4, dtype=np.uint32)
            for key, value in sparse.items():
                full[key] = value.numerator * pow(value.denominator, -1, p) % p
            corners.append(full)
        generators = np.zeros((52, 26, 26), dtype=np.int64)
        for a, entries in enumerate(native['matrices']):
            for i, j, value in entries:
                generators[a, i, j] = int(value)
        rng = random.Random(2026120509)
        coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)], dtype=np.int64)
        rng = random.Random(2026120510)
        direction = np.asarray([[rng.randrange(-2, 3) for _ in range(52)] for _ in range(4)], dtype=np.int64)
        first = ((coefficients @ generators.reshape(52, 676)).reshape(4, 26, 26) % p).astype(np.uint32)
        tangent = ((direction @ generators.reshape(52, 676)).reshape(4, 26, 26) % p).astype(np.uint32)
        bank = json.loads((BANK / 'candidates.json').read_text())
        candidate = bank['candidates'][args.candidate]
        patterns = []
        for side in ('left_half', 'right_half'):
            pattern = bank['half_patterns'][candidate[side]]
            patterns.append(np.asarray(pattern['end'] + pattern['middle'], dtype=np.int32))
        join = np.asarray(candidate['join'], dtype=np.int32)
        lib = ctypes.CDLL(str(args.library.resolve()))
        lib.f4_tensor_dual.argtypes = [ctypes.c_int, ctypes.c_uint32] + [ctypes.c_void_p] * 8
        lib.f4_tensor_dual.restype = ctypes.c_int
        lib.f4_tensor_dual_error.restype = ctypes.c_char_p
        result = np.zeros(2, dtype=np.uint32)
        before = time.process_time_ns()
        status = lib.f4_tensor_dual(26, p, corners[0].ctypes.data, corners[1].ctypes.data,
                                   first.ctypes.data, tangent.ctypes.data, patterns[0].ctypes.data,
                                   patterns[1].ctypes.data, join.ctypes.data, result.ctypes.data)
        if status:
            raise ArithmeticError(lib.f4_tensor_dual_error().decode())
        report['independent_integer_CPU_ns'] = time.process_time_ns() - before
        report['scalar'], report['directional_derivative'] = map(int, result)
        # The independent computation above never calls the producer. Only now compare.
        sys.path.insert(0, str(ROOT / 'algorithms/f4_terminal_20261205'))
        from native_albert import NativeAlbert
        before = time.process_time_ns()
        producer = NativeAlbert(2026120509, p)
        assert np.array_equal(producer.first, first)
        assert np.array_equal(producer.lower, corners[0])
        assert np.array_equal(producer.upper, corners[1])
        answer = producer.evaluate(candidate, bank['half_patterns'])
        expected = int(np.sum(answer['gradient'] * direction)) % p
        assert answer['scalar'] == int(result[0])
        assert expected == int(result[1]), (expected, int(result[1]))
        report['producer_comparison_CPU_ns'] = time.process_time_ns() - before
        report['exact_corner_coordinates_compared'] = 2 * 26**4
        report['all_native_gradient_coordinates_used'] = 208
        report['producer_scalar'] = answer['scalar']
        report['producer_directional_derivative'] = expected
        report['direction_coefficients'] = direction.tolist()
        report['passed'] = True
    except BaseException as error:
        report['error'] = repr(error)
        raise
    finally:
        report['CPU_ns'] = time.process_time_ns() - cpu
        report['wall_ns'] = time.monotonic_ns() - wall
        report['peak_RSS_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
        print(json.dumps({key: value for key, value in report.items() if key != 'direction_coefficients'}), flush=True)


if __name__ == '__main__':
    main()
