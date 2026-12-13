"""Reproduce the complete four-ghost calculation from native inputs.

Use --restore-only for the archived exact certificate. The default rebuilds
all eight finite-field kernels and verifies every reconstructed rational
column. Optional independent verification uses different exterior arithmetic.
"""
import argparse
import json
from pathlib import Path
import resource
import subprocess
import sys
from time import monotonic_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PRIMES = (1000003, 1000033, 1000037, 1000039, 1000081, 1000099, 1000117, 1000121)


def run(command, work, name):
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = monotonic_ns()
    with (work / (name + '.log')).open('w') as output, (work / (name + '.stderr')).open('w') as errors:
        result = subprocess.run(command, cwd=work, stdout=output, stderr=errors, check=False)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {'command': command, 'exit_code': result.returncode,
               'elapsed_nanoseconds': monotonic_ns() - start,
               'reported_user_seconds': repr(after.ru_utime - before.ru_utime),
               'reported_system_seconds': repr(after.ru_stime - before.ru_stime),
               'cumulative_children_peak_resident_kib': after.ru_maxrss}
    (work / (name + '-resource.json')).write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({'stage': name, 'exit_code': result.returncode}), flush=True)
    if result.returncode:
        raise SystemExit(result.returncode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--restore-only', action='store_true')
    parser.add_argument('--independent', action='store_true')
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if args.restore_only:
        run([sys.executable, '-B', str(HERE / 'bundle.py'), '--restore', '--output', str(work)],
            work, 'restore')
    else:
        run([sys.executable, '-B', str(HERE / 'prepare_ghost4.py'), '--output', str(work)],
            work, 'prepare')
        run(['g++', '-std=c++17', '-O3', str(HERE / 'ghost4_mod.cpp'), '-o', str(work / 'ghost4_mod')],
            work, 'compile-modular')
        for prime in PRIMES:
            run([str(work / 'ghost4_mod'), str(prime), '0', '189', 'seed' + str(prime)],
                work, 'mod' + str(prime))
            (work / ('mod' + str(prime) + '.log')).replace(work / ('mod' + str(prime) + '.txt'))
        run([sys.executable, '-B', str(HERE / 'reconstruct.py'), '--work', str(work),
             '--primes', *map(str, PRIMES)], work, 'reconstruct')
    run(['g++', '-std=c++17', '-O3', str(HERE / 'ghost4_exact.cpp'), '-lgmpxx', '-lgmp',
         '-o', str(work / 'ghost4_exact')], work, 'compile-rational')
    run([str(work / 'ghost4_exact'), 'exact-seeds.txt'], work, 'rational-verification')
    if args.independent:
        reviewer = ROOT / 'algorithms/physical_to80_20261213'
        run([sys.executable, '-B', str(reviewer / 'f4_ghost4_review.py'),
             '--input', str(work / 'exact-kernels.json'), '--output', str(work / 'independent-review.json')],
            work, 'independent-review')
    exact = json.loads((work / 'exact-kernels.json').read_text())
    assert exact['all_rational_reconstructions_succeeded'] and len(exact['records']) == 190
    dimension = sum(row['scalar_copies'] * row['kernel_dim'] for row in exact['records'])
    assert dimension == 30112
    print(json.dumps({'verified_types': 190, 'exact_paired_dimension': dimension,
                      'higher_lift_decision': 'open', 'score_change': 0}))


if __name__ == '__main__':
    main()
