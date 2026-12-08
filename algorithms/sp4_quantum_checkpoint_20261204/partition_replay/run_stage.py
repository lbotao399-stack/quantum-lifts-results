#!/usr/bin/env python3
"""Run one registered bounded worker stage and retain command/exit evidence."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(partition, stage, soft_cpu):
    assert stage >= 1 and 1 <= soft_cpu <= 500
    plan = json.loads((HERE / 'PLAN.json').read_text())
    assert plan['worker_sha256'] == sha(HERE / 'worker.py')
    stem = f'partition-{partition}-stage-{stage:02d}'
    log = HERE / (stem + '.txt')
    receipt = HERE / (stem + '.json')
    assert not log.exists() and not receipt.exists(), 'Each execution needs a fresh stage id'
    checkpoint = HERE / plan['jobs'][partition]['output']
    before = sha(checkpoint) if checkpoint.exists() else None
    argv = [sys.executable, str(HERE / 'worker.py'), '--partition', str(partition),
            '--soft-cpu', str(soft_cpu)]
    wall = time.monotonic_ns()
    child_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with log.open('w') as output:
        process = subprocess.Popen(argv, cwd=ROOT, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in process.stdout:
            output.write(line)
            output.flush()
            print(line, end='', flush=True)
        code = process.wait()
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = {
        'schema': 'sp4-native-replay-worker-process-receipt-v1',
        'partition': partition, 'stage': stage, 'argv': argv, 'exit_code': code,
        'worker_sha256': sha(HERE / 'worker.py'), 'launcher_sha256': sha(Path(__file__)),
        'partition_plan_sha256': sha(HERE / 'PLAN.json'),
        'checkpoint_before_sha256': before,
        'checkpoint_after_sha256': sha(checkpoint) if checkpoint.exists() else None,
        'combined_stdout_stderr': log.name, 'transcript_sha256': sha(log),
        'wall_ns': time.monotonic_ns() - wall,
        'child_user_seconds': usage.ru_utime - child_before.ru_utime,
        'child_system_seconds': usage.ru_stime - child_before.ru_stime,
        'child_peak_RSS_KiB': usage.ru_maxrss,
        'environment': {key: os.environ.get(key) for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS')},
        'scientific_result_location': checkpoint.name,
        'resource_scope': 'One fresh launcher has exactly one child worker. The worker checkpoint reports its native-replay stage CPU time separately; this process receipt includes imports and process startup.'}
    receipt.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'execution_receipt': receipt.name, 'exit_code': code}), flush=True)
    return code


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partition', type=int, choices=(0, 1), required=True)
    parser.add_argument('--stage', type=int, required=True)
    parser.add_argument('--soft-cpu', type=int, default=500)
    args = parser.parse_args()
    sys.exit(main(args.partition, args.stage, args.soft_cpu))
