"""Every-entry Cartan change comparison on the registered public controls."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import time

from cartan import matrix, quotient_basis
from orthogonal_glueball_cartan_basis import matrix as reference
from terminal_commutators import words


def run(out):
    started, cpu = time.monotonic(), time.process_time()
    records = []
    for power in (6, 7, 8):
        weight = (power - 2, power - 2, 2, 2, 2)
        assert quotient_basis(weight) == words(weight)
        for shifted in ((power - 1, power - 3, 2, 2, 2),
                        (power - 2, power - 2, 3, 1, 2),
                        (power - 2, power - 2, 2, 3, 1)):
            assert quotient_basis(shifted) == words(shifted)
        a, b = matrix(power), reference(power)
        assert a == b
        digest = sha256(json.dumps([[str(a[i, j]) for j in range(a.ncols())]
                                    for i in range(a.nrows())], separators=(',', ':')).encode()).hexdigest()
        records.append({'power': power, 'complete_dimension': a.nrows(),
                        'all_entries_checked': a.nrows() * a.ncols(), 'matrix_sha256': digest})
        print('Complete Cartan change control', power, a.nrows(), flush=True)
    result = {'passed': True, 'known_controls_only': True, 'records': records,
              'new_harder_task_computed': False, 'performance_gate_claim': False,
              'wall_seconds': time.monotonic() - started, 'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'source_sha256': sha256((Path(__file__).parent / 'cartan.py').read_bytes()).hexdigest()}
    Path(out).write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.out)
