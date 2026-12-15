"""Reproduce task-independent full dependency and controlled cancellation checks.

This development supervisor is outside each synthetic resource envelope and
does not claim a discovery trial. It sends control input only, never algebra.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import signal
import subprocess
import sys
import time

from dependency_manifest import build, verify

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main(workspace):
    if workspace.exists():
        raise FileExistsError('A complete synthetic control needs a fresh workspace')
    workspace.parent.mkdir(parents=True, exist_ok=True)
    manifest_path = workspace.with_name(workspace.name + '-source-manifest.json')
    if manifest_path.exists():
        raise FileExistsError('The synthetic source manifest already exists')
    dependencies = build()
    sources = {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
        for path in (HERE / 'resource_envelope.py', HERE / 'dependency_manifest.py',
                     HERE / 'runtime_probe.py', HERE / 'runtime_controls.py',
                     HERE / 'storage.py', HERE / 'allocation.py')}
    manifest = {'schema': 'task-independent-runtime-control-v8', 'sources': sources,
        'installed_dependencies': dependencies, 'task_selected': False}
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + '\n')
    prefix = [sys.executable, '-I', '-S', '-B', str(HERE / 'resource_envelope.py')]
    operations = []

    def invoke(arguments, expected=0):
        result = subprocess.run(prefix + arguments, cwd=ROOT, text=True, capture_output=True)
        operations.append({'arguments': arguments, 'exit_code': result.returncode,
            'stdout': result.stdout, 'stderr': result.stderr})
        if result.returncode != expected:
            raise ArithmeticError('Synthetic runtime control failed: ' + result.stdout + result.stderr)
        return result

    invoke(['start', '--workspace', str(workspace), '--source-manifest', str(manifest_path),
        '--wall-seconds', '300', '--cpu-seconds', '600', '--memory-mib', '16384',
        '--controller-memory-mib', '1024', '--disk-mib', '10240'])

    def stage_arguments(name, mode):
        output = workspace / 'artifacts' / name
        return ['run', '--workspace', str(workspace), '--stage', name, '--timeout-seconds', '60',
            '--worker-cpu-seconds', '30', '--write-root', str(output), '--',
            str(HERE / 'runtime_probe.py'), '--mode', mode, '--out', str(output / 'result.json')]

    invoke(stage_arguments('complete-dependency-import', 'success'))
    before_refusal = json.loads((workspace / 'TRIAL.json').read_text())
    arguments = stage_arguments('preflight-refusal', 'success')
    arguments[arguments.index('--write-root') + 1] = str(workspace / 'not-an-artifact-root')
    invoke(arguments, expected=2)
    after_refusal = json.loads((workspace / 'TRIAL.json').read_text())
    refused = after_refusal['controller_invocations'][-1]
    if (refused['status'] != 'refused' or refused['accepted']
            or len(after_refusal['stages']) != len(before_refusal['stages'])
            or len(after_refusal['controller_invocations']) != len(before_refusal['controller_invocations']) + 1
            or after_refusal['started_monotonic_ns'] != before_refusal['started_monotonic_ns']
            or after_refusal['cpu_seconds_charged_upper_bound'] - before_refusal['cpu_seconds_charged_upper_bound']
                != refused['controller']['charged_cpu_seconds_upper_bound']):
        raise ArithmeticError('A pre-stage refusal escaped permanent controller CPU accounting')
    invoke(stage_arguments('retained-worker-failure', 'failure'), expected=2)
    failed = json.loads((workspace / 'TRIAL.json').read_text())['stages'][-1]
    if failed['status'] != 'failed' or failed['accepted'] or failed['exit_code'] != 1:
        raise ArithmeticError('The deliberately failed worker was not retained honestly')
    for name, method in [('stdin-cancel', 'standard-input'), ('signal-cancel', 'direct-SIGINT')]:
        arguments = stage_arguments(name, 'await-cancel')
        process = subprocess.Popen(prefix + arguments, cwd=ROOT, text=True,
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        result_path = workspace / 'artifacts' / name / 'result.json'
        deadline = time.monotonic() + 15
        while not result_path.exists() and process.poll() is None and time.monotonic() < deadline:
            time.sleep(0.02)
        if not result_path.exists():
            process.kill()
            output, _ = process.communicate()
            raise ArithmeticError('The cancellation worker did not produce its prescribed partial: ' + output)
        if method == 'standard-input':
            process.stdin.write(json.dumps({'action': 'cancel',
                'reason': 'Prescribed task-independent cancellation after saved partial output'}) + '\n')
            process.stdin.flush()
        else:
            process.send_signal(signal.SIGINT)
        output, _ = process.communicate(timeout=30)
        operations.append({'arguments': arguments, 'cancellation_method': method,
            'exit_code': process.returncode, 'stdout': output})
        if process.returncode != 2:
            raise ArithmeticError('The cancelled controller did not finalize explicitly: ' + output)
        state = json.loads((workspace / 'TRIAL.json').read_text())
        stage = state['stages'][-1]
        if stage['status'] != 'cancelled' or stage['accepted'] or not stage['cancellation']:
            raise ArithmeticError('The original stage did not retain a finalized cancellation receipt')
        if stage['worker_cpu_seconds'] < 0 or stage['exit_code'] not in (-9, -15):
            raise ArithmeticError('The cancelled worker has no valid measured and reaped result')
    invoke(stage_arguments('sqlite-atomic-stream', 'sqlite-atomic-stream'))
    storage = json.loads((workspace / 'artifacts/sqlite-atomic-stream/result.json').read_text())
    before_finish = json.loads((workspace / 'TRIAL.json').read_text())
    streamed = before_finish['stages'][-1]
    if (storage['large_file_bytes'] <= before_finish['limits']['controller_memory_bytes']
            or storage['large_file_allocated_bytes'] < storage['large_file_bytes']
            or streamed['output_sha256'][storage['large_file']] != storage['large_file_sha256']):
        raise ArithmeticError('The complete streamed-hash control above the controller AS limit failed')
    invoke(['finish', '--workspace', str(workspace)])
    state = json.loads((workspace / 'TRIAL.json').read_text())
    if not state['resource_compliant'] or any(stage['status'] == 'reserved' for stage in state['stages']):
        raise ArithmeticError('A synthetic control has an unresolved stage or resource result')
    charge = state['start_controller']['charged_cpu_seconds_upper_bound']
    charge += sum(item['controller']['charged_cpu_seconds_upper_bound'] for item in state['controller_invocations'])
    charge += sum(item['worker_cpu_seconds_charged_upper_bound'] for item in state['stages'])
    if charge != state['cpu_seconds_charged_upper_bound']:
        raise ArithmeticError('The complete invocation and worker CPU ledger does not add up')
    deadline = state['started_monotonic_ns'] + state['limits']['wall_seconds'] * 10**9
    if any(item['permanent_wall_deadline_monotonic_ns'] != deadline
           or item['wall_alarm_seconds_remaining_at_checkpoint'] <= 0
           for item in state['controller_invocations']):
        raise ArithmeticError('A controller invocation did not retain the permanent wall alarm')
    limits = state['limits']
    if limits['controller_memory_bytes'] + limits['worker_memory_bytes'] + limits['tmpfs_file_data_memory_reservation_bytes'] != limits['aggregate_memory_bytes']:
        raise ArithmeticError('The process-plus-tmpfs memory reservation differs')
    corrupt = json.loads(json.dumps(dependencies))
    first = next(iter(corrupt['files']))
    corrupt['files'][first] = '0' * 64
    try:
        verify(corrupt)
    except ValueError:
        rejected_changed_dependency = True
    else:
        raise ArithmeticError('A changed dependency digest was accepted')
    corrupt = json.loads(json.dumps(dependencies))
    corrupt['files'].pop(first)
    try:
        verify(corrupt)
    except ValueError:
        rejected_missing_dependency = True
    else:
        raise ArithmeticError('An incomplete dependency inventory was accepted')
    receipt = {'schema': 'task-independent-runtime-controls-v2', 'passed': True,
        'task_selected': False, 'score_claim': 0, 'source_pins': sources,
        'source_manifest_sha256': sha256(manifest_path.read_bytes()).hexdigest(),
        'runtime_state_sha256': sha256((workspace / 'TRIAL.json').read_bytes()).hexdigest(),
        'installed_dependency_files': dependencies['file_count'],
        'installed_dependency_bytes': dependencies['total_file_bytes'],
        'stages': [{key: stage.get(key) for key in ('stage', 'status', 'accepted', 'exit_code',
            'worker_cpu_seconds', 'controller', 'cancellation', 'installed_dependencies_unchanged',
            'aggregate_RSS_peak_upper_bound_bytes')} for stage in state['stages']],
        'rejected_changed_dependency': rejected_changed_dependency,
        'rejected_missing_dependency': rejected_missing_dependency,
        'pre_stage_refusal_charged': True,
        'controller_invocations': state['controller_invocations'],
        'complete_cpu_charge_sum': charge,
        'permanent_controller_wall_alarm_retained': True,
        'sqlite_atomic_stream_control': storage,
        'filesystem_envelope': state['filesystem_envelope'],
        'aggregate_memory_reservations': {key: limits[key] for key in
            ('controller_memory_bytes', 'worker_memory_bytes', 'tmpfs_file_data_memory_reservation_bytes', 'aggregate_memory_bytes')},
        'operations': operations,
        'scope': 'Synthetic controls with no quantum input. The outside supervisor sends only control events; its resources are not claimed as part of a new discovery trial.'}
    receipt_path = workspace.with_name(workspace.name + '-review.json')
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'passed': True, 'receipt': str(receipt_path),
        'resource_compliant': True, 'dependencies': dependencies['file_count'], 'score_claim': 0}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace', type=Path, required=True)
    main(parser.parse_args().workspace.resolve())
