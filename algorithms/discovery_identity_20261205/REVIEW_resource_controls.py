#!/usr/bin/env python3
"""Independent synthetic controls for the generic timed trial runner.

The fixed probe contains no mathematical input. Every failed runner attempt,
its policy log, and its resource receipt remain in the output directory.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNTIME = HERE / 'trial_runtime.py'
PROBE = HERE / 'REVIEW_resource_probe.py'
REGISTER = HERE / 'REVIEW_RESOURCE_CONTROL_REGISTER.json'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def invoke(arguments, timeout=20):
    started = time.monotonic_ns()
    result = subprocess.run([sys.executable, '-B', str(RUNTIME), *map(str, arguments)],
                            cwd=ROOT, text=True, capture_output=True, timeout=timeout)
    return {'command': list(map(str, arguments)), 'returncode': result.returncode,
            'stdout': result.stdout, 'stderr': result.stderr,
            'wall_ns': time.monotonic_ns() - started}


def clock_values(value, prefix=''):
    result = {}
    for key, entry in value.items():
        path = prefix + key
        if isinstance(entry, dict) and key != 'stages':
            result.update(clock_values(entry, path + '.'))
        elif isinstance(entry, (str, int, float)) and ('start' in key.lower() or 'disclosed' in key.lower()) and ('monotonic' in key.lower() or 'utc' in key.lower()):
            result[path] = entry
    return result


def start(directory, sources, args, disk=32):
    directory.mkdir(parents=True)
    workspace = directory / 'trial'
    workspace.mkdir()
    manifest = directory / 'source-manifest.json'
    all_sources = [RUNTIME, *sources]
    if (HERE / 'trial_worker.py').exists():
        all_sources.append(HERE / 'trial_worker.py')
    manifest.write_text(json.dumps({'sources': {str(p.relative_to(ROOT)): digest(p) for p in all_sources},
        'dependency_roots': [str(args.dependency_root.resolve())]}, indent=2) + '\n')
    command = ['start', '--workspace', workspace, '--source-manifest', manifest,
               '--wall-seconds', '60', '--cpu-seconds', '60', '--memory-mib', '1024',
               '--controller-memory-mib', '256', '--disk-mib', str(disk),
               '--generic-commit', args.generic_commit]
    result = invoke(command)
    assert result['returncode'] == 0, result
    ledger = read(workspace / 'TRIAL.json')
    assert clock_values(ledger), ledger
    return workspace, command, result, ledger


def stage(workspace, name, case, script=PROBE, timeout=5, worker_cpu=None, extra=()):
    before = set((workspace / 'stages').glob('*/run_receipt.json')) if (workspace / 'stages').exists() else set()
    command = ['run', '--workspace', workspace, '--stage', name,
               '--timeout-seconds', str(timeout), '--write-root', workspace / 'artifacts']
    if worker_cpu is not None:
        command += ['--worker-cpu-seconds', str(worker_cpu)]
    command += ['--', script, case, *extra]
    result = invoke(command, timeout=max(15, timeout + 10))
    following = set((workspace / 'stages').glob('*/run_receipt.json')) if (workspace / 'stages').exists() else set()
    created = sorted(following - before)
    assert len(created) <= 1, created
    receipt = read(created[0]) if created else None
    result['stage_receipt'] = receipt
    result['stage_receipt_path'] = str(created[0].relative_to(ROOT)) if created else None
    if created:
        stdout = created[0].parent / 'stdout.log'
        policy = created[0].parent / 'policy.jsonl'
        result['worker_stdout'] = stdout.read_text() if stdout.exists() else ''
        result['worker_policy'] = policy.read_text() if policy.exists() else ''
    return result


def accepted(result):
    receipt = result['stage_receipt']
    return receipt is not None and receipt.get('status') == 'accepted'


def finish(workspace):
    result = invoke(['finish', '--workspace', workspace])
    result['ledger'] = read(workspace / 'TRIAL.json')
    return result


def main(args):
    started = time.monotonic_ns()
    args.output = args.output.resolve()
    assert len(args.generic_commit) == 40 and all(c in '0123456789abcdef' for c in args.generic_commit)
    assert not args.output.exists(), 'Every synthetic run uses a fresh directory; earlier failures are preserved.'
    args.output.mkdir(parents=True)
    expected = read(REGISTER)
    sources = [RUNTIME, PROBE, Path(__file__), REGISTER]
    pins = {str(p.relative_to(ROOT)): digest(p) for p in sources}
    cases = []
    record = {'schema': 'independent-trial-resource-controls-v1', 'passed': False,
              'generic_commit': args.generic_commit, 'source_sha256': pins,
              'scope': expected['scope'], 'cases': cases}
    report = args.output / 'REVIEW_RESOURCE_CONTROLS.json'

    def save():
        record['wall_ns'] = time.monotonic_ns() - started
        report.write_text(json.dumps(record, indent=2) + '\n')

    try:
        workspace, command, begin, initial = start(args.output / 'noop', [PROBE], args)
        first = stage(workspace, 'first', 'noop', extra=['--output', workspace / 'artifacts/first.json'])
        assert accepted(first), first
        middle = read(workspace / 'TRIAL.json')
        restart = invoke(command)
        assert restart['returncode'] != 0, restart
        assert clock_values(read(workspace / 'TRIAL.json')) == clock_values(middle)
        second = stage(workspace, 'second', 'noop', extra=['--output', workspace / 'artifacts/second.json'])
        assert accepted(second), second
        final = read(workspace / 'TRIAL.json')
        assert all(clock_values(final).get(k) == v for k, v in clock_values(initial).items())
        assert clock_values(middle) == clock_values(final)
        assert initial['task_disclosed_monotonic_ns'] is None
        assert middle['task_disclosed_monotonic_ns'] >= initial['started_monotonic_ns']
        assert initial['cpu_seconds_charged_upper_bound'] < middle['cpu_seconds_charged_upper_bound'] < final['cpu_seconds_charged_upper_bound']
        assert len(final['stages']) == 2
        cases.append({'name': 'noop_and_persistent_clock', 'passed': True, 'start': begin,
                      'first': first, 'restart_refusal': restart, 'second': second,
                      'ledger_after_first': middle, 'finish': finish(workspace)})
        save()
        for name, case, should_accept, timeout, worker_cpu in (
            ('allocation_limit', 'allocation', True, 5, None),
            ('cpu_limit', 'cpu', False, 5, 1),
            ('wall_limit', 'wall', False, 1, None),
            ('python_subprocess_denial', 'subprocess', False, 5, None),
            ('native_fork_denial', 'fork', True, 5, None),
            ('archived_answer_read_denial', 'archive', False, 5, None),
            ('aggregate_disk_limit', 'disk', False, 5, None)):
            workspace, _, begin, initial = start(args.output / name, [PROBE], args, disk=8 if case == 'disk' else 32)
            extra = []
            if case == 'archive':
                forbidden = args.output / name / 'archived-answer.json'
                forbidden.write_text('{"synthetic_answer":"not a mathematical result"}\n')
                extra = ['--forbidden', forbidden]
            if case == 'disk':
                extra = ['--output', workspace / 'artifacts/oversized']
            result = stage(workspace, name, case, timeout=timeout, worker_cpu=worker_cpu, extra=extra)
            assert result['stage_receipt'] is not None, result
            assert accepted(result) == should_accept, result
            if case in ('subprocess', 'archive'):
                assert result['stage_receipt']['status'] == 'blocked-input', result
                assert result['worker_policy'], result
            if case == 'fork':
                assert '"native_fork_denied_by_seccomp": true' in result['worker_stdout'], result
            if case == 'allocation':
                assert '"allocation_denied": true' in result['worker_stdout'], result
            final_clock = clock_values(read(workspace / 'TRIAL.json'))
            assert all(final_clock.get(k) == v for k, v in clock_values(initial).items())
            cases.append({'name': name, 'passed': True, 'start': begin, 'attempt': result, 'finish': finish(workspace)})
            save()
        changed = HERE / 'REVIEW_resource_changed_probe.py'
        original = PROBE.read_bytes()
        assert not changed.exists() or changed.read_bytes() == original, 'Do not overwrite an unrelated source-copy control.'
        changed.write_bytes(original)
        try:
            workspace, _, begin, initial = start(args.output / 'changed_source_refusal', [changed], args)
            changed.write_bytes(original + b'\n# Deliberate synthetic after-start pin change.\n')
            result = stage(workspace, 'changed-source', 'noop', script=changed,
                           extra=['--output', workspace / 'artifacts/forbidden-marker.json'])
            assert not accepted(result), result
            assert result['returncode'] != 0 or result['stage_receipt'] is not None, result
            assert not (workspace / 'artifacts/forbidden-marker.json').exists()
        finally:
            changed.write_bytes(original)
        cases.append({'name': 'changed_source_refusal', 'passed': True, 'start': begin,
                      'attempt': result, 'restored_source_sha256': digest(changed), 'finish': finish(workspace)})
        assert {c['name'] for c in cases} == {c['name'] for c in expected['controls']}
        assert all(digest(ROOT / p) == v for p, v in pins.items())
        record['passed'] = True
        save()
        print(json.dumps({'passed': True, 'controls': len(cases), 'wall_ns': record['wall_ns'], 'report': str(report)}), flush=True)
    except Exception as error:
        record['failure'] = {'exception': type(error).__name__, 'message': str(error), 'traceback': traceback.format_exc()}
        save()
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generic-commit', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--dependency-root', type=Path, default=ROOT.parent / 'quantum_deps')
    main(parser.parse_args())
