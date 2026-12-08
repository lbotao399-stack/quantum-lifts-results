"""Durable complete one-third-jet bank with all source/action coordinates."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
from decimal import Decimal, ROUND_CEILING
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
import numpy as np
from third_bank import recipes
from third_batch import ThirdBatch, exact_action_recipe
from incremental_rank import IncrementalRank

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent / 'f4_complete_source_20261205'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    temporary = path.with_suffix('.writing.json')
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')
    temporary.replace(path)


def scientific_pins():
    own = ('third-plan.json', 'third_batch.py', 'third_bank.py', 'run_third.py',
           'check_third.py', 'third-controls.json')
    related = ('f4_complete_source_20261205/native_words.cpp',
               'f4_complete_source_20261205/native_batch.py',
               'f4_complete_source_20261205/batched_trace.py',
               'f4_complete_source_20261205/incremental_rank.py',
               'f4_complete_source_20261205/build.py',
               'f4_complete_source_20261205/rank-controls.json',
               'f4_native_checkpoint_20261204/third_jet.py',
               'f4_resume_20261204/opened_gradient.py',
               'f4_resume_20261204/native26.json.gz',
               'f4_complete_action_20261204/literal_trace.py',
               'f4_complete_action_20261204/native_jets.py',
               'f4_complete_action_20261204/refined-inventory.json',
               'f4_complete_action_20261204/POLARIZATION.md',
               'f4_action_completion_20261204/trace_partition_bounds.py',
               'symplectic_independent_20261204/characters.py')
    return {**{name: digest(HERE / name) for name in own},
            **{'../' + name: digest(HERE.parent / name) for name in related}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--build-receipt', type=Path, required=True)
    parser.add_argument('--controls', type=Path, default=HERE / 'third-controls.json')
    parser.add_argument('--max-blocks', type=int)
    args = parser.parse_args()
    plan = json.loads((HERE / 'third-plan.json').read_text())
    initial_cap = plan['resource_limits']['cumulative_process_cpu_seconds']
    resource.setrlimit(resource.RLIMIT_CPU, (initial_cap, initial_cap + 5))
    memory = plan['resource_limits']['address_space_bytes']
    resource.setrlimit(resource.RLIMIT_AS, (memory, memory))
    pins = scientific_pins()
    build = json.loads(args.build_receipt.read_text())
    assert build['exit_status'] == 0
    assert build['source_sha256'] == digest(COMMON / 'native_words.cpp')
    assert build['binary_sha256'] == digest(args.library)
    controls = json.loads(args.controls.read_text())
    assert controls['passed'] and controls['library_sha256'] == digest(args.library)
    for name, value in controls['code_sha256'].items():
        assert value == digest(HERE / name)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    state_path = out / 'state.json'
    wall_start = time.monotonic_ns()
    if state_path.exists():
        state = json.loads(state_path.read_text())
        assert state['source_hashes'] == pins
        assert state['library_sha256'] == digest(args.library)
        assert state['build_receipt_sha256'] == digest(args.build_receipt)
        assert state['control_receipt_sha256'] == digest(args.controls)
        if state['status'] in ('complete_basis', 'complete_bank', 'budget_exhausted'):
            raise ValueError('completed attempts are immutable')
        for name in ('recipes.json', 'cases.json', 'exact-actions.json'):
            assert state['input_artifact_sha256'][name] == digest(out / name)
        previous_stop = 0
        for stage in state['stages']:
            assert stage['source_frame_sha256'] == digest(out / f'frame-{previous_stop:05d}.npy')
            assert stage['action_frame_sha256'] == digest(out / f'action-{previous_stop:05d}.npy')
            previous_stop = stage['recipes']
        assert previous_stop == state['ranked_recipes']
        bank = json.loads((out / 'recipes.json').read_text())
    else:
        # This includes interpreter/import CPU in the first registered run.
        bank, cases = recipes(plan['recipe_count'], plan['recipe_seed'])
        actions = [exact_action_recipe(row['traces']) for row in bank]
        write(out / 'recipes.json', bank)
        write(out / 'cases.json', cases)
        write(out / 'exact-actions.json', actions)
        (out / 'build-receipt.json').write_bytes(args.build_receipt.read_bytes())
        (out / 'arithmetic-controls.json').write_bytes(args.controls.read_bytes())
        charged_build_ns = int((Decimal(str(build['cpu_seconds'])) * 10**9).to_integral_value(rounding=ROUND_CEILING))
        state = {'schema': 'F4-complete-third-jet-attempt-v1', 'source_hashes': pins,
                 'library_sha256': digest(args.library), 'build_receipt_sha256': digest(args.build_receipt),
                 'control_receipt_sha256': digest(args.controls),
                 'input_artifact_sha256': {name: digest(out / name) for name in ('recipes.json', 'cases.json', 'exact-actions.json')},
                 'status': 'running', 'completed_recipes': 0, 'ranked_recipes': 0, 'rank': 0,
                 'native_dimension': 904, 'source_coordinates_per_point': 208, 'action_coordinates_per_point': 312,
                 'point_seeds': plan['point_seeds'], 'prime': 1009, 'stages': [], 'runs': [],
                 'cpu_ns': charged_build_ns, 'wall_ns_from_worker_entry': 0,
                 'build_cpu_ns_charged': charged_build_ns,
                 'build_time_scope': 'Original compiler receipt charged in full; nanosecond charge rounds its reported CPU seconds upward.',
                 'peak_rss_bytes': build['peak_rss_bytes'], 'score_points': 0}
        write(state_path, state)
    previous_cpu = state['cpu_ns']
    previous_wall = state['wall_ns_from_worker_entry']
    budget = plan['resource_limits']['cumulative_process_cpu_seconds'] * 10**9
    if budget - previous_cpu < 30 * 10**9:
        raise ValueError('insufficient remaining registered CPU budget')
    remaining_seconds = (budget - previous_cpu) // 10**9
    resource.setrlimit(resource.RLIMIT_CPU, (remaining_seconds, remaining_seconds + 5))
    columns = len(plan['point_seeds']) * 208
    assert columns == plan['source_frame_columns'] == 1664
    ranker = IncrementalRank(columns, args.library)
    if state['ranked_recipes']:
        assert digest(out / state['rank_state_file']) == state['rank_state_sha256']
        ranker.load(out / state['rank_state_file'])
    engine = ThirdBatch(plan['point_seeds'], 1009, args.library,
                        cache_size=plan['resource_limits']['maximum_cache_entries'])
    block_size = plan['resource_limits']['block_recipes']
    blocks_this_run = 0

    def checkpoint(status='running'):
        state['status'] = status
        state['cpu_ns'] = previous_cpu + time.process_time_ns()
        state['wall_ns_from_worker_entry'] = previous_wall + time.monotonic_ns() - wall_start
        state['peak_rss_bytes'] = max(state['peak_rss_bytes'], resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
        state['cache'] = engine.stats()
        write(state_path, state)

    try:
        for start in range(state['ranked_recipes'], len(bank), block_size):
            stop = min(start + block_size, len(bank))
            source_path = out / f'frame-{start:05d}.npy'
            action_path = out / f'action-{start:05d}.npy'
            mode = 'r+' if source_path.exists() else 'w+'
            source = np.lib.format.open_memmap(source_path, mode=mode, dtype='<u2', shape=(stop-start, len(plan['point_seeds']), 208))
            action = np.lib.format.open_memmap(action_path, mode=mode, dtype='<u2', shape=(stop-start, len(plan['point_seeds']), 312))
            if state['completed_recipes'] > start:
                partial = state['partial_block']
                assert partial['start'] == start and partial['stop'] == stop
                assert len(partial['rows']) == state['completed_recipes'] - start
                for offset, row in enumerate(partial['rows']):
                    assert row['index'] == start + offset
                    assert row['source_sha256'] == hashlib.sha256(source[offset].tobytes()).hexdigest()
                    assert row['action_sha256'] == hashlib.sha256(action[offset].tobytes()).hexdigest()
            else:
                state['partial_block'] = {'start': start, 'stop': stop, 'rows': []}
            for index in range(max(start, state['completed_recipes']), stop):
                if previous_cpu + time.process_time_ns() > budget - 90 * 10**9:
                    checkpoint('budget_exhausted')
                    return
                values, derivatives = engine.evaluate(bank[index]['traces'])
                source[index-start] = values.reshape(len(plan['point_seeds']), 208)
                action[index-start] = derivatives.reshape(len(plan['point_seeds']), 312)
                source.flush()
                action.flush()
                state['partial_block']['rows'].append({'index': index,
                    'source_sha256': hashlib.sha256(source[index-start].tobytes()).hexdigest(),
                    'action_sha256': hashlib.sha256(action[index-start].tobytes()).hexdigest()})
                state['completed_recipes'] = index + 1
                checkpoint()
            increment = ranker.add(np.asarray(source).reshape(stop-start, columns), range(start, stop))
            if len(ranker.pivots) > 904:
                raise ArithmeticError('the exact904-dimensional character bound was exceeded')
            rank_path = out / f'rank-state-{stop:05d}.npz'
            ranker.save(rank_path)
            state['rank_state_file'] = rank_path.name
            state['rank_state_sha256'] = digest(rank_path)
            state['ranked_recipes'] = stop
            state['rank'] = len(ranker.pivots)
            state['stages'].append({'recipes': stop, 'rank': state['rank'], 'increment': increment,
                                    'source_frame_sha256': digest(source_path), 'action_frame_sha256': digest(action_path),
                                    'cpu_ns': previous_cpu + time.process_time_ns()})
            del state['partial_block']
            checkpoint()
            print(json.dumps({'recipes': stop, 'rank': state['rank'], 'cpu_ns': state['cpu_ns'],
                              'peak_rss_bytes': state['peak_rss_bytes']}), flush=True)
            blocks_this_run += 1
            if state['rank'] == 904:
                checkpoint('complete_basis')
                return
            if args.max_blocks and blocks_this_run >= args.max_blocks:
                checkpoint('paused')
                return
        checkpoint('complete_bank')
    except BaseException as error:
        state['error'] = {'type': type(error).__name__, 'message': str(error)}
        checkpoint('interrupted')
        raise
    finally:
        state['runs'].append({'process_cpu_ns': time.process_time_ns(),
                              'wall_ns_from_worker_entry': time.monotonic_ns() - wall_start,
                              'ending_status': state['status']})
        checkpoint(state['status'])
        engine.close()


if __name__ == '__main__':
    main()
