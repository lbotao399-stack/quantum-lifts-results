#!/usr/bin/env python3
"""Regenerate or verify the complete SO(7) packet, with hashed receipts."""
from pathlib import Path
import argparse
import datetime
import hashlib
import importlib.metadata
import json
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = '70d6a04ba13824eaf397d809b575622641195752'


def save(name, value):
    path = HERE / name
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--full', action='store_true')
    group.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    start = time.monotonic()
    runtime = 'algorithms/su3_second_correction_20261118/runtime/work/cluster-next-v2.nosync/work/'
    imports = ['algorithms/physical_block_20261124/native.py']
    imports += [runtime + 'so8-bmn/vendor/fortuity/' + name for name in (
        '__init__.py', 'full/__init__.py', 'full/letters.py', 'full/words.py',
        'full/wordenum.py', 'full/q1.py')]
    imports += [runtime + 'so8-protected/q1d_exact.py']
    for name in imports:
        immutable = subprocess.check_output(['git', 'show', f'{BASE}:{name}'], cwd=ROOT)
        assert (ROOT / name).read_bytes() == immutable, name
    save('input_manifest.json', {
        'repository': 'https://github.com/lbotao399-stack/quantum-lifts-results',
        'imported_head_at_execution': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
        'verified_immutable_import_base': BASE,
        'imports': [{'path': name, 'sha256': hashlib.sha256((ROOT / name).read_bytes()).hexdigest()} for name in imports],
        'python': sys.version,
        'packages': {name: importlib.metadata.version(name) for name in ('python-flint', 'numpy', 'sympy')},
        'primary_sources': [
            'https://arxiv.org/pdf/2306.04673v2',
            'https://arxiv.org/html/2511.09519v1',
            'https://arxiv.org/html/2610.22332v3',
            'https://arxiv.org/html/1612.00809v1'],
        'physical_convention': 'Existing CFLT convention; tr(T_A T_B)=delta_AB; no new field/coupling normalization.'})
    commands = (['build.py'] if args.full else []) + [
        'channel.py', 'complete_charges.py', 'primary.py', 'calibration.py', 'independent.py']
    records = []
    save('execution_receipt.json', {'passed': False, 'status': 'running', 'steps': []})
    environment = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with (HERE / 'execution.log').open('w') as output:
        for command in commands:
            before = time.monotonic()
            print('Running', command, flush=True)
            result = subprocess.run([sys.executable, str(HERE / command)], cwd=ROOT,
                                    env=environment, stdout=output, stderr=subprocess.STDOUT)
            output.flush()
            records.append({'script': command, 'returncode': result.returncode,
                            'seconds': time.monotonic() - before})
            save('execution_receipt.json', {'passed': False,
                'status': 'running' if result.returncode == 0 else 'failed', 'steps': records})
            if result.returncode:
                raise RuntimeError(command)
    files = []
    for path in sorted(HERE.iterdir()):
        if path.suffix in ('.py', '.cpp', '.md', '.json', '.gz') and path.name != 'execution_receipt.json':
            files.append({'path': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
    save('execution_receipt.json', {'passed': True, 'status': 'complete',
        'mode': 'full regeneration' if args.full else 'stored-frame replay with complete independent Wick recomputation',
        'utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'steps': records,
        'seconds': time.monotonic() - start, 'files': files})
    print('Complete SO7 exact packet passed.', flush=True)


if __name__ == '__main__':
    main()
