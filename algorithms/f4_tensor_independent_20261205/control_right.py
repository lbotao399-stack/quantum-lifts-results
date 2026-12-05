"""Exact controls for the additionally exported right source and boundary."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
resource.setrlimit(resource.RLIMIT_CPU, (90, 95))
resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
cpu, wall = time.process_time_ns(), time.monotonic_ns()
paths = [HERE / 'integer_reverse_right.cpp', HERE / 'oracle_right.py', HERE / 'check.py',
         HERE / 'control_right.py', HERE / 'RIGHT_REPLAY_PLAN.json',
         ROOT / 'algorithms/f4_terminal_followup_20261205/native_albert.py']
pins = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}
registration = {'schema': 'f4-right-source-control-registration-v1', 'sha256': pins,
                'controls': [[candidate, prime] for prime in (1009, 1013) for candidate in (0, 17)],
                'point_seed': 2026120509, 'registered_before_controls': True}
(HERE / 'RIGHT_CONTROL_REGISTRATION.json').write_text(json.dumps(registration, sort_keys=True, indent=2) + '\n')
report = {'schema': 'f4-integer-right-source-controls-v1', 'passed': False, 'controls': []}
try:
    import numpy as np
    from oracle_right import IntegerRightOracle
    sys.path.insert(0, str(ROOT / 'algorithms/f4_terminal_followup_20261205'))
    from native_albert import NativeAlbert
    bank = json.loads((ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank/candidates.json').read_text())
    for prime in (1009, 1013):
        independent = IntegerRightOracle(HERE / 'runtime/integer_reverse_right.so', prime)
        producer = NativeAlbert(2026120509, prime)
        for candidate_id in (0, 17):
            actual = independent.evaluate(2026120509, bank['candidates'][candidate_id], bank['half_patterns'])
            expected = producer.evaluate(bank['candidates'][candidate_id], bank['half_patterns'])
            forward = json.loads((HERE / f'check-{candidate_id}-{prime}.json').read_text())
            assert actual['scalar'] == expected['scalar'] == forward['scalar']
            for a, b in [('gradient', 'gradient'), ('middle_preimage', 'middle_preimage'),
                         ('right_preimage', 'right_middle_preimage'), ('boundary', 'middle_boundary')]:
                assert np.array_equal(actual[a], expected[b]), (candidate_id, prime, a)
            assert int(np.sum(actual['gradient'] * np.asarray(forward['direction_coefficients']))) % prime == forward['directional_derivative']
            report['controls'].append({'candidate_id': candidate_id, 'prime': prime,
                'scalar': actual['scalar'], 'complete_terminal_coordinates': 208,
                'complete_left_source_coordinates': 312, 'complete_right_source_coordinates': 312,
                'complete_boundary_coordinates': 312,
                'right_source_sha256': hashlib.sha256(actual['right_preimage'].astype('<u2').tobytes()).hexdigest(),
                'boundary_sha256': hashlib.sha256(actual['boundary'].astype('<u2').tobytes()).hexdigest()})
    report['passed'] = True
except BaseException as error:
    report['error'] = repr(error)
    raise
finally:
    report['CPU_ns'] = time.process_time_ns() - cpu
    report['wall_ns'] = time.monotonic_ns() - wall
    report['peak_RSS_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    (HERE / 'RIGHT_CONTROLS.json').write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print(json.dumps(report), flush=True)
