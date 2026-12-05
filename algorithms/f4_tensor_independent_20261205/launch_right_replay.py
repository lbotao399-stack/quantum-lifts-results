"""Run the frozen 701-row replay with whole-worker wait4 accounting."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
from decimal import Decimal

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')
    temporary.replace(path)


def main():
    wall = time.monotonic_ns()
    receipt = ROOT / 'algorithms/f4_terminal_followup_20261205/checkpoints/prefix-0121/receipt.json'
    plan = ROOT / 'algorithms/f4_terminal_followup_20261205/plan.json'
    out = HERE / 'full-replay-followup701.json'
    registration = HERE / 'WHOLE_WORKER_701_REGISTRATION.json'
    accounting = HERE / 'WHOLE_WORKER_701.json'
    for path in (out, registration, accounting):
        assert not path.exists(), 'Every prior attempt is immutable; do not overwrite.'
    source = json.loads(receipt.read_text())
    assert source['rank'] == 701 and len(source['completed']) == 121
    assert len(source['certificate']['added_candidate_ids']) == 110
    assert json.loads((HERE / 'RIGHT_CONTROLS.json').read_text())['passed']
    assert json.loads((HERE / 'full-replay-first48.json').read_text())['passed']
    paths = [Path(__file__).resolve(), HERE / 'replay_right.py', HERE / 'RIGHT_REPLAY_PLAN.json',
             HERE / 'RIGHT_CONTROLS.json', HERE / 'full-replay-first48.json',
             HERE / 'full-replay-first48-registration.json', receipt, plan]
    command = [sys.executable, str(HERE / 'replay_right.py'), '--receipt', str(receipt),
               '--plan', str(plan), '--out', str(out), '--stop', '121', '--cpu-seconds', '2390']
    save(registration, {
        'schema': 'f4-whole-worker-701-registration-v1',
        'registered_before_worker': True,
        'sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
        'command': command,
        'selected_new_rows': 110, 'points_per_row': 5,
        'whole_worker_CPU_hard_seconds': 2390,
        'whole_controller_CPU_hard_seconds': 10,
        'aggregate_CPU_hard_seconds': 2400,
        'elapsed_hard_seconds': 3600,
        'address_space_bytes_per_process': 1073741824,
        'workers': 1,
        'accounting': 'wait4 includes worker startup and final serialization. Controller has a separate whole-process hard cap. The controller sets its lower CPU cap only after spawning, so the child does not inherit that lower cap.',
        'prior_stages': 'Original591 and separately registered right controls are reused; this is the distinct future-followup allowance in RIGHT_REPLAY_PLAN.json.',
        'score_points': 0,
    })
    env = dict(os.environ)
    for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
        env[name] = '1'
    resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    with (HERE / 'full-replay-followup701.log').open('xb') as log:
        process = subprocess.Popen(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
        resource.setrlimit(resource.RLIMIT_CPU, (9, 10))
        killed = False
        while True:
            pid, status, usage = os.wait4(process.pid, os.WNOHANG)
            if pid:
                break
            if time.monotonic_ns() - wall > 3600 * 10**9:
                process.kill()
                killed = True
            time.sleep(1)
        process.returncode = os.waitstatus_to_exitcode(status)
    worker_ns = int((Decimal(str(usage.ru_utime)) + Decimal(str(usage.ru_stime))) * 10**9)
    result = json.loads(out.read_text()) if out.exists() else {}
    value = {
        'schema': 'f4-whole-worker-701-accounting-v1',
        'registration_sha256': sha(registration),
        'exit_code': process.returncode,
        'elapsed_limit_kill': killed,
        'whole_worker_CPU_ns': worker_ns,
        'whole_worker_peak_RSS_bytes': usage.ru_maxrss * 1024,
        'controller_whole_process_CPU_charge_ns': 10 * 10**9,
        'aggregate_CPU_upper_bound_ns': worker_ns + 10 * 10**9,
        'elapsed_ns_through_worker_reap': time.monotonic_ns() - wall,
        'worker_result_sha256': sha(out) if out.exists() else None,
        'worker_passed': result.get('passed', False),
        'matched_scalars': result.get('matched_scalars', 0),
        'scope': 'The controller CPU charge is its enforced hard cap, not a fabricated measured duration. The exact wait4 worker measurement includes all interpreter startup and serialization. No descendants are created by the replay worker.',
    }
    save(accounting, value)
    print(json.dumps(value), flush=True)
    return process.returncode


if __name__ == '__main__':
    sys.exit(main())
