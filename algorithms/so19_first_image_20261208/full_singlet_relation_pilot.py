"""Exact full spin/flavour-singlet relation count; no cochain projection.

The character multiplicity is a dimension calculation. It is not an
operator selecting a subspace and does not certify a first-image quotient.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
import sys
import time

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (2147483648, 2147483648))
    resource.setrlimit(resource.RLIMIT_CPU, (180, 185))
    started_wall = time.monotonic()
    started_cpu = time.process_time()
    receipt = {
        'registration_commit': '9e34a8844efccbfb967e6f2f689fef9368caf2ad',
        'registration_sha256': sha256((HERE / 'REGISTER.json').read_bytes()).hexdigest(),
        'status': 'started', 'complete_first_image_decision': False,
        'limits': {'cpu_soft_seconds': 180, 'cpu_hard_seconds': 185,
                   'address_space_bytes': 2147483648},
        'group': 'SO(19)', 'power': 10, 'source_order': 4,
        'weight_dotted_first': [6, 6, 4, 4, 4], 'length': 24,
        'scope': 'All spin/flavour-singlet finite-specialization relations in the entire first-jet weight, including every Taylor type; no differential or quotient rank is inferred.'
    }

    def save():
        receipt['cpu_seconds'] = time.process_time() - started_cpu
        receipt['wall_seconds'] = time.monotonic() - started_wall
        receipt['peak_rss_kib'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        args.out.write_text(json.dumps(receipt, indent=2) + '\n')

    def stop(signum, frame):
        receipt['status'] = 'stopped_cpu_limit'
        save()
        print(json.dumps(receipt), flush=True)
        raise SystemExit(124)

    signal.signal(signal.SIGXCPU, stop)
    save()
    try:
        sys.path.insert(0, str(HERE / 'native_inputs'))
        from orthogonal_glueball_sources import physical_image_relations
        receipt['dimension'] = physical_image_relations(10, 4, 19)
        receipt['status'] = 'complete_exact_dimension'
        save()
    except Exception as error:
        receipt['status'] = 'stopped_exception'
        receipt['exception'] = {'type': type(error).__name__, 'message': str(error)}
        save()
        raise
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    main()
