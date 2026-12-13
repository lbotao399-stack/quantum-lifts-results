"""Restore the full ghost-deletion certificate and replay its rational equations."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def run(command, work):
    result = subprocess.run(command, cwd=work, check=False)
    if result.returncode:
        raise SystemExit(result.returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    run([sys.executable, '-B', str(HERE/'bundle.py'), '--restore', '--output', str(work)], work)
    primes = json.loads((work/'primes.json').read_text())
    run([sys.executable, '-B', str(HERE/'recover_targets.py'), '--work', str(work),
         '--primes', *map(str, primes)], work)
    run([sys.executable, '-B', str(HERE/'recover_maps.py'), '--work', str(work), '--count', '16'], work)
    run(['g++', '-std=c++17', '-O2', str(HERE/'exact.cpp'), '-lgmpxx', '-lgmp', '-o', str(work/'exact')], work)
    run([str(work/'exact')], work)


if __name__ == '__main__':
    main()
