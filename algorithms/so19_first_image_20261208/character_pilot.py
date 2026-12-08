"""Registered exact whole-weight size/finite-relation pilot; no image decision.

The stable ordered quotient is counted by its full trace-generator Hilbert
series, retaining both odd first jets and all three scalar flavours. Native
finite-relation multiplicities use the pinned character implementation.
"""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import resource
import signal
import sys
import time

HERE = Path(__file__).resolve().parent


def full_ordered_dimension(weight):
    """Coefficient of the exact free graded-commutative even-trace series."""
    import numpy as np
    dimensions = tuple(value + 1 for value in weight)
    coefficients = np.zeros(dimensions, dtype=object)
    coefficients[(0,) * 5] = 1
    generators = sorted(g for g in product(
        range(2), range(2), *(range(value + 1) for value in weight[2:])
    ) if sum(g) and sum(g) % 2 == 0)
    for generator in generators:
        previous = coefficients
        following = previous.copy()
        maximum = min(value // step for value, step in zip(weight, generator) if step)
        if (generator[0] + generator[1]) % 2:
            maximum = min(maximum, 1)
        for multiplicity in range(1, maximum + 1):
            shift = tuple(multiplicity * step for step in generator)
            target = tuple(slice(step, value + 1) for step, value in zip(shift, weight))
            source = tuple(slice(0, value + 1 - step) for step, value in zip(shift, weight))
            following[target] += previous[source]
        coefficients = following
    return int(coefficients[tuple(weight)]), generators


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
        'calculations': []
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
        for weight in ((4, 4, 2, 2, 2), (6, 6, 4, 4, 4)):
            dimension, generators = full_ordered_dimension(weight)
            receipt['calculations'].append({
                'kind': 'full_stable_ordered_first_jet_quotient_dimension',
                'weight_dotted_first': weight, 'dimension': dimension,
                'complete_trace_generator_count': len(generators),
                'generator_order_sha256': sha256(json.dumps(generators, separators=(',', ':')).encode()).hexdigest(),
                'scope': 'Entire balanced weight; no singlet restriction and no finite-colour relation is removed.'
            })
            save()
            print(json.dumps(receipt['calculations'][-1]), flush=True)
        sys.path.insert(0, str(HERE / 'native_inputs'))
        from orthogonal_glueball_sources import relations, physical_image_relations
        for power, order, colours in ((10, 4, 19), (10, 5, 19)):
            shape = (power-order, power-order) + (3,) * order
            degree = sum(shape)
            for length in (degree, degree-1):
                value = relations(shape, length, colours)
                receipt['calculations'].append({
                    'kind': 'full_native_Taylor_type_finite_relation_dimension',
                    'group': f'SO({colours})', 'power': power,
                    'source_order': order, 'Taylor_diagram': shape,
                    'length': length, 'dimension': value,
                    'scope': 'Exact characteristic-zero multiplicity of the complete finite-specialization kernel in this entire Taylor type; not its differential rank.'
                })
                save()
                print(json.dumps(receipt['calculations'][-1]), flush=True)
        receipt['status'] = 'complete_registered_size_pilot'
        save()
    except (MemoryError, Exception) as error:
        receipt['status'] = 'stopped_exception'
        receipt['exception'] = {'type': type(error).__name__, 'message': str(error)}
        save()
        raise
    print(json.dumps(receipt), flush=True)


if __name__ == '__main__':
    main()
