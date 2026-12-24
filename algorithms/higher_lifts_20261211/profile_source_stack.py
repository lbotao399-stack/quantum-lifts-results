"""Profile a prescribed immutable source window without changing its algebra."""
from fractions import Fraction
from hashlib import sha256
import argparse
import cProfile
import gzip
import json
from pathlib import Path
import pstats
import resource
import time

from first_image_frame import HERE, CyclicDressedRelation, PfaffianCoefficient, natural_leading_terms
from source_acceleration import SourceCoefficientCache


def run(checkpoint, offset, count, out):
    assert not out.exists()
    checkpoint = checkpoint.resolve()
    data = checkpoint.read_bytes()
    digest = sha256(data).hexdigest()
    original = json.loads(gzip.decompress(data))
    rows = original['contraction_rows'][offset:offset + count]
    assert len(rows) == count and count > 0
    snapshot = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
                for name in original['source_snapshot_before']}
    assert snapshot == original['source_snapshot_before']
    extra = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
             for path in (Path(__file__).resolve(), HERE / 'source_acceleration.py')}
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    coefficients = SourceCoefficientCache(relation)
    profiler = cProfile.Profile()
    cpu, wall = time.process_time(), time.monotonic()
    mismatches = []
    actual = []
    profiler.enable()
    for number, row in enumerate(rows, offset):
        parent = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                       for trace in row['parent'])
        value = sum((factor * coefficients.coefficient(word)
                     for word, factor in natural_leading_terms(parent).items()), Fraction())
        actual.append(str(value))
        if value != Fraction(row['source_coefficient']):
            mismatches.append({'row': number, 'actual': str(value),
                               'expected': row['source_coefficient']})
    profiler.disable()
    processor_seconds, wall_seconds = time.process_time() - cpu, time.monotonic() - wall
    statistics = pstats.Stats(profiler)
    functions = []
    for (filename, line, function), (primitive, total, own, cumulative, callers) in statistics.stats.items():
        try:
            filename = str(Path(filename).resolve().relative_to(HERE.parent.parent))
        except ValueError:
            pass
        functions.append({'file': filename, 'line': line, 'function': function,
                          'primitive_calls': primitive, 'total_calls': total,
                          'own_seconds': own, 'cumulative_seconds': cumulative})
    functions.sort(key=lambda row: (-row['cumulative_seconds'], row['file'], row['line']))
    assert sha256(checkpoint.read_bytes()).hexdigest() == digest
    after = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
             for name in snapshot}
    extra_after = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
                   for name in extra}
    assert after == snapshot and extra_after == extra
    result = {'status': 'passed_profiled_source_window' if not mismatches else 'failed_profiled_source_window',
              'checkpoint_path': str(checkpoint.relative_to(HERE.parent.parent)),
              'checkpoint_sha256': digest, 'row_offset': offset, 'row_count': count,
              'source_snapshot_before': snapshot, 'source_snapshot_after': after,
              'profile_source_snapshot_before': extra, 'profile_source_snapshot_after': extra_after,
              'actual_source_coefficients': actual, 'mismatches': mismatches,
              'processor_seconds_with_profiler': processor_seconds,
              'wall_seconds_with_profiler': wall_seconds,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'source_coefficient_cache': coefficients.statistics(), 'functions': functions,
              'scope': 'Cold prescribed source window with profiling overhead. The full native polynomial and every source coefficient are retained. No first-image or performance-gate claim.'}
    out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'processor_seconds_with_profiler',
                                                  'source_coefficient_cache')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--offset', type=int, default=7059)
    parser.add_argument('--rows', type=int, default=50)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.checkpoint, args.offset, args.rows, args.out)
