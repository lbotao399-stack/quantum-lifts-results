"""Rebuild the frozen path routine and replay only direct Sp(5) verification.

No producer search, source projector, harmonic operation or changed native
equation is used.  The frozen reviewer reconstructs path contractions,
complete raising kernels, characters and integer determinant checks.
"""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / 'algorithms/transfer_20261212'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def run():
    started = time.monotonic_ns()
    task = PACKET/'trials/2/artifacts/disclosure/TASK.json'
    certificate = PACKET/'trials/2/artifacts/generation/certificate.json'
    expected = PACKET/'trials/2/artifacts/review/review.json'
    sources = [PACKET/name for name in ('paths.cpp', 'stage.py', 'sp.py', 'characters.py',
                                       'symbolic_target.py', 'validation.py', 'orientation.py')]
    with tempfile.TemporaryDirectory(prefix='quantum-transfer-review-') as folder:
        folder = Path(folder)
        for path in sources:
            shutil.copyfile(path, folder/path.name)
        compile_command = ['g++', '-std=c++17', '-O3', '-fPIC', '-shared',
                           str(folder/'paths.cpp'), '-o', str(folder/'libpaths.so')]
        compiled = subprocess.run(compile_command, check=True, capture_output=True, text=True)
        compiler = subprocess.run(['g++', '--version'], check=True, capture_output=True, text=True).stdout
        out = folder/'review'
        out.mkdir()
        command = [sys.executable, '-B', str(folder/'stage.py'), 'review', str(out), str(task), str(certificate)]
        environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        affinity = min(os.sched_getaffinity(0))
        def single_cpu():
            os.sched_setaffinity(0, {affinity})
        process = subprocess.run(command, check=True, capture_output=True, text=True,
                                 env=environment, preexec_fn=single_cpu)
        result = json.loads((out/'review.json').read_bytes())
        assert result['passed'] and (out/'review.json').read_bytes() == expected.read_bytes()
        record = {
            'passed': True,
            'purpose': 'Post-trial direct Sp5 verification; no new discovery or score credit.',
            'compile_exit_code': compiled.returncode,
            'review_exit_code': process.returncode,
            'review_stdout': process.stdout,
            'review_stderr': process.stderr,
            'review_sha256': digest(out/'review.json'),
            'archived_review_sha256': digest(expected),
            'scientific_bytes_identical': True,
            'direct_review': result,
            'single_cpu': affinity,
            'elapsed_ns_including_compilation': time.monotonic_ns()-started,
            'compiler': compiler,
            'rebuilt_library_sha256': digest(folder/'libpaths.so'),
            'projection_applied': False,
            'operations': ['Full signed path contractions', 'Complete raising-equation kernels',
                           'Independent symmetric-group characters', 'Integer minor determinants',
                           'Complete native residual and boundary functional substitutions'],
            'pins': {str(path.relative_to(ROOT)): digest(path)
                     for path in sources+[Path(__file__), task, certificate, expected]},
        }
    (HERE/'transfer-sp-review.json').write_text(json.dumps(record, indent=2)+'\n')
    print(json.dumps({key: record[key] for key in ('passed', 'review_exit_code',
        'scientific_bytes_identical', 'projection_applied', 'elapsed_ns_including_compilation')}))


if __name__ == '__main__':
    run()
