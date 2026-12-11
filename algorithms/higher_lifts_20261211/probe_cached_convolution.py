"""Complete native convolution controls with content-checked packed-input reuse."""
from fractions import Fraction
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import resource
import sys
import time

from first_image_frame import HERE, CyclicDressedRelation, PfaffianCoefficient, natural_leading_terms
from so11_algebra import inverse_natural_trace
from source_acceleration import SourceCoefficientCache
from source_convolution_native import compile_library
from source_convolution_cached import CachedNativeConvolution as NativeConvolution


def source_relation():
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    return relation


def boundary_controls(library):
    relation = source_relation()
    adapter = NativeConvolution(relation, library, True)
    zero = (0, 0, 0, 0)
    success = [
        ('positive_signed128_boundary', {zero: Fraction((1 << 127) - 1)}, {zero: Fraction(1)}),
        ('negative_signed128_boundary', {zero: Fraction(-(1 << 127))}, {zero: Fraction(1)}),
        ('negative_low_limb', {zero: Fraction(-(1 << 127) + 13)}, {zero: Fraction(1)}),
        ('different_rational_denominators', {zero: Fraction(1, 3), (1, 0, 0, 0): Fraction(-7, 5)},
                                            {zero: Fraction(2, 7), (2, 0, 0, 0): Fraction(11, 13)}),
        ('negative_exterior_sign', {(2, 0, 0, 0): Fraction(1)}, {(1, 0, 0, 0): Fraction(1)}),
        ('repeated_odd_marker', {(1, 0, 0, 0): Fraction(1)}, {(1, 0, 0, 0): Fraction(1)}),
        ('bulk_degree_rejection', {(0, 0, 0, 2): Fraction(1)}, {(0, 0, 0, 1): Fraction(1)}),
        ('empty_left_polynomial', {}, {zero: Fraction(1)}),
    ]
    rows = []
    for name, left, right in success:
        result = adapter(left, right)
        rows.append({'name': name, 'result': [[key, str(value)] for key, value in sorted(result.items())]})
    assert not adapter.mismatches
    failures = [
        ('input_overflow', {zero: Fraction(1 << 127)}, {zero: Fraction(1)}),
        ('product_overflow', {zero: Fraction(1 << 126)}, {zero: Fraction(4)}),
        ('exterior_negation_overflow', {(2, 0, 0, 0): Fraction(-(1 << 127))},
                                        {(1, 0, 0, 0): Fraction(1)}),
        ('sum_overflow', {(1, 0, 0, 0): Fraction(1 << 126), (2, 0, 0, 0): Fraction(1 << 126)},
                         {(2, 0, 0, 0): Fraction(1), (1, 0, 0, 0): Fraction(-1)}),
    ]
    for name, left, right in failures:
        try:
            adapter(left, right)
        except ArithmeticError as error:
            rows.append({'name': name, 'rejected_before_result_acceptance': True, 'message': str(error)})
        else:
            raise AssertionError(('Overflow was not rejected', name))
    mutable = {zero: Fraction(2, 3), (1, 0, 0, 0): Fraction(7, 11)}
    unit = {zero: Fraction(1)}
    adapter(mutable, unit)
    adapter(mutable, unit)
    mutable[zero] = Fraction(-5, 13)
    adapter(mutable, unit)
    del mutable[(1, 0, 0, 0)]
    mutable[(2, 0, 0, 0)] = Fraction(17, 19)
    adapter(mutable, unit)
    assert not adapter.mismatches and adapter.packed_invalidations >= 2 and adapter.packed_hits > 0
    rows.append({'name': 'exact_snapshot_reuse_and_content_mutation',
                 'passed': True, 'cache_statistics': adapter.statistics()['packed_input_cache']})
    adapter.close()
    relation.clear()
    return rows


def run(checkpoint, offset, count, work, out, verify_every_convolution):
    assert not out.exists()
    checkpoint = checkpoint.resolve()
    data = checkpoint.read_bytes()
    checkpoint_hash = sha256(data).hexdigest()
    original = json.loads(gzip.decompress(data))
    selected = original['contraction_rows'][offset:offset + count]
    assert len(selected) == count and count > 0
    source_paths = {name: HERE.parent.parent / name for name in original['source_snapshot_before']}
    source_paths.update({str(path.relative_to(HERE.parent.parent)): path
                         for path in (Path(__file__).resolve(), HERE / 'source_acceleration.py',
                                      HERE / 'source_convolution_native.py', HERE / 'source_convolution_native.cpp',
                                      HERE / 'source_convolution_cached.py',
                                      Path(sys.modules['fortuity.full.letters'].__file__).resolve(),
                                      Path(sys.modules['fortuity.full.q1'].__file__).resolve())})
    before = {name: sha256(path.read_bytes()).hexdigest() for name, path in source_paths.items()}
    assert all(before[name] == value for name, value in original['source_snapshot_before'].items())
    library, compilation = compile_library(work)
    controls = boundary_controls(library)
    relation = source_relation()
    adapter = NativeConvolution(relation, library, verify_every_convolution)
    relation.mul = adapter
    coefficients = SourceCoefficientCache(relation)
    cpu, wall = time.process_time(), time.monotonic()
    record = {'status': 'running_native_convolution_source_control',
              'checkpoint_path': str(checkpoint.relative_to(HERE.parent.parent)),
              'checkpoint_sha256': checkpoint_hash, 'row_offset': offset,
              'prescribed_row_count': count, 'source_snapshot_before': before,
              'compilation': compilation, 'boundary_controls': controls,
              'rows': [], 'source_mismatches': [], 'native_failures': [],
              'full_first_image_decision': False, 'performance_gate_claim': False}

    def save():
        assert sha256(checkpoint.read_bytes()).hexdigest() == checkpoint_hash
        record.update(processor_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      source_coefficient_cache=coefficients.statistics(),
                      convolution_statistics=adapter.statistics(),
                      convolution_mismatches=adapter.mismatches)
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
        temporary.replace(out)

    for number, row in enumerate(selected, offset):
        parent = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                       for trace in row['parent'])
        try:
            value = sum((factor * coefficients.coefficient(word)
                         for word, factor in natural_leading_terms(parent).items()), Fraction())
        except ArithmeticError as error:
            record['native_failures'].append({'row': number, 'message': str(error)})
            break
        record['rows'].append({'parent': row['parent'], 'source_coefficient': str(value)})
        if value != Fraction(row['source_coefficient']):
            record['source_mismatches'].append({'row': number, 'actual': str(value),
                                                'expected': row['source_coefficient']})
        if (number + 1 - offset) % 128 == 0:
            relation.clear()
            adapter.clear_packed_inputs()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (number + 1 - offset) % 25 == 0:
            save()
            print(json.dumps({'rows': len(record['rows']), 'source_mismatches': len(record['source_mismatches']),
                              'convolution_mismatches': len(adapter.mismatches),
                              'processor_seconds': record['processor_seconds']}), flush=True)
    after = {name: sha256(path.read_bytes()).hexdigest() for name, path in source_paths.items()}
    assert after == before
    record.update(source_snapshot_after=after,
                  status=('passed_complete_native_convolution_control'
                          if len(record['rows']) == count and not record['source_mismatches'] and
                          not record['native_failures'] and not adapter.mismatches
                          else 'failed_native_convolution_control'))
    save()
    adapter.close()
    relation.clear()
    print(json.dumps({key: record[key] for key in ('status', 'processor_seconds',
                                                  'convolution_statistics')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--offset', type=int, default=0)
    parser.add_argument('--rows', type=int, default=1000)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--verify-every-convolution', action='store_true')
    args = parser.parse_args()
    run(args.checkpoint, args.offset, args.rows, args.work, args.out, args.verify_every_convolution)
