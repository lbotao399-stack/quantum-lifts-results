#!/usr/bin/env python3
"""Record one bounded scientific child process without external time utilities."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--log', type=Path, required=True)
parser.add_argument('--receipt', type=Path, required=True)
parser.add_argument('command', nargs=argparse.REMAINDER)
args = parser.parse_args()
command = args.command[1:] if args.command[:1] == ['--'] else args.command
assert command and not args.log.exists() and not args.receipt.exists()
started = time.monotonic_ns()
with args.log.open('wb') as stream:
    result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT)
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
receipt = {'schema': 'single-bounded-child-process-resource-receipt-v1',
           'command': command, 'exit_code': result.returncode,
           'wall_ns': time.monotonic_ns() - started,
           'child_user_seconds': usage.ru_utime, 'child_system_seconds': usage.ru_stime,
           'child_peak_rss_bytes': usage.ru_maxrss * 1024,
           'log_sha256': hashlib.sha256(args.log.read_bytes()).hexdigest(),
           'wrapper_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
           'scope': 'Single child including its final serialization and exit; no reference comparison or performance gate.'}
args.receipt.write_text(json.dumps(receipt, indent=2) + '\n')
print(json.dumps(receipt), flush=True)
raise SystemExit(result.returncode)
