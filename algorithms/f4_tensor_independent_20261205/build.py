"""Build the independent integer oracle and retain the complete compiler receipt."""
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
out = HERE / 'runtime'
out.mkdir(exist_ok=True)
source = HERE / 'forward_dual.cpp'
library = out / 'forward_dual.so'
paths = [source, HERE / 'check.py', HERE / 'PLAN.json', HERE / 'build.py',
         ROOT / 'algorithms/f4_terminal_20261205/native_albert.py',
         ROOT / 'algorithms/f4_resume_20261204/native26.json.gz',
         ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank/cubic.json',
         ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank/candidates.json']
pin = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}
(HERE / 'REGISTRATION.json').write_text(json.dumps({'schema': 'f4-forward-dual-input-pins-v1',
    'sha256': pin, 'registered_before_native_controls': True}, sort_keys=True, indent=2) + '\n')
command = ['g++', '-O3', '-std=c++17', '-shared', '-fPIC', str(source), '-o', str(library)]
before = resource.getrusage(resource.RUSAGE_CHILDREN)
start = time.monotonic_ns()
result = subprocess.run(command, capture_output=True, text=True)
after = resource.getrusage(resource.RUSAGE_CHILDREN)
receipt = {'command': command, 'exit_code': result.returncode, 'stdout': result.stdout, 'stderr': result.stderr,
           'compiler_version': subprocess.check_output(['g++', '--version'], text=True),
           'compiler_CPU_seconds': (after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime),
           'wall_ns': time.monotonic_ns()-start, 'compiler_peak_RSS_bytes': after.ru_maxrss * 1024,
           'source_sha256': pin[str(source.relative_to(ROOT))]}
if result.returncode == 0:
    receipt['library_sha256'] = hashlib.sha256(library.read_bytes()).hexdigest()
(HERE / 'BUILD.json').write_text(json.dumps(receipt, sort_keys=True, indent=2) + '\n')
print(json.dumps(receipt))
result.check_returncode()
