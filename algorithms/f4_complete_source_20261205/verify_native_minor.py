"""Independently rebuild every selected native entry with the published C++ oracle.

The numerical recursion is middle_native/opened.cpp, not the producer's
native_words.cpp/batched_trace.py. Completed tiles are immutable and resumable.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import argparse
from hashlib import sha256
import gzip
import json
import math
from pathlib import Path
import resource
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent / 'f4_native_checkpoint_20261204/middle_native'


def file_hash(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def object_hash(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def cpu():
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + child.ru_utime + child.ru_stime


def write_json(path, value):
    temporary = path.with_suffix('.writing.json')
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', choices=('prefix225', 'prefix2989'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--max-tiles', type=int)
    args = parser.parse_args()
    started_wall = time.monotonic()
    registration_path = HERE / 'native-replay-registration.json'
    registration = json.loads(registration_path.read_text())
    for name, expected in registration['files'].items():
        if file_hash(HERE / name) != expected:
            raise ValueError('registered verification input changed: ' + name)
    registration_sha = file_hash(registration_path)
    plan = json.loads((HERE / 'native-replay-plan.json').read_text())
    specification = plan['cases'][args.case]
    certificate_path = HERE / specification['certificate_directory']
    meta = json.loads((certificate_path / 'certificate.json').read_text())
    if file_hash(certificate_path / 'certificate.json') != specification['certificate_sha256']:
        raise ValueError('selected native certificate changed')
    if meta['rank_lower_bound'] != specification['rank'] or meta['prime'] != 1009:
        raise ValueError('unregistered native minor')
    resource.setrlimit(resource.RLIMIT_AS, (plan['address_space_bytes'],) * 2)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    state_path = out / 'state.json'
    if state_path.exists():
        state = json.loads(state_path.read_text())
        checksum = state.pop('checkpoint_sha256')
        if object_hash(state) != checksum:
            raise ValueError('independent checkpoint checksum changed')
        if state['registration_sha256'] != registration_sha or state['case'] != args.case:
            raise ValueError('independent checkpoint is for a different registered case')
        if state['status'] in ('complete', 'failed', 'budget_exhausted'):
            raise ValueError('completed verification attempts are immutable')
        prior_cpu = state['cpu_seconds']
        prior_wall = state['wall_seconds']
    else:
        prior_cpu = prior_wall = 0
        state = {'schema': 'f4-independent-native-minor-replay-v1',
                 'case': args.case, 'registration_sha256': registration_sha,
                 'certificate_sha256': specification['certificate_sha256'],
                 'status': 'running', 'tiles': [], 'runs': [],
                 'rank_lower_bound': meta['rank_lower_bound'],
                 'full_native_dimension': 3720, 'score_points': 0,
                 'oracle': 'Published middle_native/opened.cpp and native.py; no producer cache or rank transport imported.',
                 'shared_assumptions': 'Pinned native full26 generators and original labelled-slot validation and native jet conventions.'}
    remaining = specification['total_cpu_seconds'] - prior_cpu
    if remaining < 30:
        raise ValueError('insufficient remaining registered verification CPU')
    stage_limit = min(plan['stage_cpu_seconds'], remaining)
    resource.setrlimit(resource.RLIMIT_CPU, (math.ceil(stage_limit) + 5, math.ceil(stage_limit) + 10))

    def checkpoint(status):
        state.pop('checkpoint_sha256', None)
        state['status'] = status
        state['cpu_seconds'] = prior_cpu + cpu()
        state['wall_seconds'] = prior_wall + time.monotonic() - started_wall
        state['peak_rss_bytes'] = max(state.get('peak_rss_bytes', 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024)
        state['checkpoint_sha256'] = object_hash(state)
        write_json(state_path, state)

    def stop(signum, frame):
        raise TimeoutError('registered verification stage CPU exhausted')

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, stage_limit - 5 - time.process_time()))
    checkpoint('running')
    try:
        binary = out / 'independent-opened.so'
        source = ORACLE / 'opened.cpp'
        command = ['c++', '-std=c++17', '-O3', '-fPIC', '-shared', str(source), '-o', str(binary)]
        if 'build' not in state:
            build_started = cpu()
            subprocess.run(command, check=True, capture_output=True, text=True, timeout=60)
            state['build'] = {'source_sha256': file_hash(source), 'binary_sha256': file_hash(binary),
                              'command': command,
                              'compiler': subprocess.check_output(['c++', '--version'], text=True).splitlines()[0],
                              'cpu_seconds_including_compiler': cpu() - build_started}
            checkpoint('running')
        else:
            if state['build']['source_sha256'] != file_hash(source) or state['build']['binary_sha256'] != file_hash(binary):
                raise ValueError('independent compiled oracle changed')
        import numpy as np
        import flint
        from flint import nmod_mat
        sys.path.insert(0, str(ORACLE))
        from native import NativeOpening
        versions = {'python': sys.version, 'numpy': np.__version__, 'python_flint': flint.__version__}
        if state.get('versions', versions) != versions:
            raise ValueError('verification runtime changed on resume')
        state['versions'] = versions
        packed = (certificate_path / 'minor.u16.gz').read_bytes()
        if sha256(packed).hexdigest() != meta['minor_compressed_sha256']:
            raise ValueError('compressed selected minor changed')
        raw = gzip.decompress(packed)
        if sha256(raw).hexdigest() != meta['minor_uncompressed_sha256']:
            raise ValueError('selected minor changed')
        original = np.frombuffer(raw, dtype='<u2').reshape(meta['shape'])
        if original.shape != (specification['rank'],) * 2:
            raise ValueError('invalid original minor shape')
        bank_raw = (certificate_path / 'recipes.json').read_bytes()
        if sha256(bank_raw).hexdigest() != meta['recipe_sha256']:
            raise ValueError('selected original recipes changed')
        bank = json.loads(bank_raw)
        if len(bank) != len(original):
            raise ValueError('native row count differs from recipe count')
        columns = meta['column_point_coordinate_indices']
        if len(columns) != len(set(columns)) or len(columns) != len(original):
            raise ValueError('invalid native column selection')
        groups = {}
        for column, frame in enumerate(columns):
            point, coordinate = divmod(frame, 312)
            if not 0 <= point < len(meta['point_seeds']):
                raise ValueError('native point index out of range')
            groups.setdefault(point, []).append((column, coordinate))
        schedule = [(point, start, min(start + plan['tile_rows'], len(bank)))
                    for point in sorted(groups)
                    for start in range(0, len(bank), plan['tile_rows'])]
        if len(state['tiles']) > len(schedule):
            raise ValueError('extra independent checkpoint tiles')
        fresh = np.zeros_like(original)
        for index, saved in enumerate(state['tiles']):
            point, start, stop = schedule[index]
            name = f'point-{point:02d}-rows-{start:05d}.npy'
            if (saved['point'], saved['start'], saved['stop'], saved['file']) != (point, start, stop, name):
                raise ValueError('independent checkpoint is not the registered tile prefix')
            if file_hash(out / name) != saved['sha256']:
                raise ValueError('saved independent native tile changed')
            values = np.load(out / name, allow_pickle=False)
            selected_columns = [x[0] for x in groups[point]]
            if values.dtype != np.dtype('<u2') or values.shape != (stop-start, len(selected_columns)):
                raise ValueError('saved native tile has invalid shape or dtype')
            if not np.array_equal(values, original[start:stop, selected_columns]):
                raise ArithmeticError('saved independent native values differ from original minor')
            fresh[np.ix_(range(start, stop), selected_columns)] = values
        engine = None
        current_point = None
        completed_this_stage = 0
        try:
            for point, start, stop in schedule[len(state['tiles']):]:
                if cpu() > stage_limit - 20:
                    checkpoint('paused' if prior_cpu + cpu() < specification['total_cpu_seconds'] - 30 else 'budget_exhausted')
                    return
                if point != current_point:
                    if engine is not None:
                        engine.close()
                    engine = NativeOpening(binary, meta['point_seeds'][point], 1009, plan['maximum_cache_entries'])
                    current_point = point
                selected_columns = [x[0] for x in groups[point]]
                native_coordinates = [x[1] for x in groups[point]]
                values = np.empty((stop-start, len(selected_columns)), dtype='<u2')
                for row in range(start, stop):
                    vector = engine.middle(bank[row]['traces']).reshape(312)
                    values[row-start] = vector[native_coordinates]
                expected = original[start:stop, selected_columns]
                if not np.array_equal(values, expected):
                    bad = np.argwhere(values != expected)
                    state['mismatch'] = {'point': point, 'start': start,
                        'entries': [[int(start+i), int(selected_columns[j]), int(values[i,j]), int(expected[i,j])]
                                    for i,j in bad[:20]]}
                    raise ArithmeticError('fresh independent native trace entries differ')
                name = f'point-{point:02d}-rows-{start:05d}.npy'
                temporary = out / (name + '.writing')
                with temporary.open('wb') as handle:
                    np.save(handle, values, allow_pickle=False)
                    handle.flush()
                    os.fsync(handle.fileno())
                temporary.replace(out / name)
                state['tiles'].append({'point': point, 'start': start, 'stop': stop,
                    'file': name, 'sha256': file_hash(out / name), 'entries': int(values.size)})
                fresh[np.ix_(range(start, stop), selected_columns)] = values
                state['verified_entries'] = sum(x['entries'] for x in state['tiles'])
                state['cache'] = engine.statistics()
                checkpoint('running')
                completed_this_stage += 1
                if stop == len(bank) or completed_this_stage % 16 == 0:
                    print(json.dumps({'verified_point': point, 'through_row': stop,
                        'verified_entries': state['verified_entries'], 'cpu_seconds': state['cpu_seconds']}), flush=True)
                if args.max_tiles and completed_this_stage >= args.max_tiles:
                    checkpoint('paused')
                    return
        finally:
            if engine is not None:
                engine.close()
        if not np.array_equal(fresh, original) or sha256(fresh.tobytes()).hexdigest() != meta['minor_uncompressed_sha256']:
            raise ArithmeticError('complete independently rebuilt native minor differs')
        determinant = int(nmod_mat(len(fresh), len(fresh), memoryview(fresh).cast('B').cast('H'), 1009).det())
        if not determinant or determinant != meta['minor_determinant']:
            raise ArithmeticError('independent exact native determinant differs')
        state.update(passed=True, verified_entries=int(fresh.size), point_count=len(groups),
                     minor_determinant=determinant, minor_uncompressed_sha256=sha256(fresh.tobytes()).hexdigest(),
                     complete_source_basis=(len(fresh) == 3720))
        checkpoint('complete')
        print(json.dumps({key: state[key] for key in ('status', 'rank_lower_bound', 'verified_entries',
                                                     'minor_determinant', 'cpu_seconds', 'peak_rss_bytes')}), flush=True)
    except TimeoutError as error:
        state['last_pause_reason'] = str(error)
        checkpoint('paused' if prior_cpu + cpu() < specification['total_cpu_seconds'] - 30 else 'budget_exhausted')
    except BaseException as error:
        state['error'] = {'type': type(error).__name__, 'message': str(error)}
        checkpoint('failed')
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        state['runs'].append({'cpu_seconds_including_compiler': cpu(),
                              'wall_seconds': time.monotonic() - started_wall,
                              'ending_status': state['status']})
        checkpoint(state['status'])


if __name__ == '__main__':
    main()
