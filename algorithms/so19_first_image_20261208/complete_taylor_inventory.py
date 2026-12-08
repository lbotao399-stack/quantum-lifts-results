"""All Taylor types of the entire SO19 fifth-source first-image channel.

Littlewood--Richardson tableaux are enumerated directly; no representation
projector is constructed. The full finite-relation characters are evaluated
once per length, then all invariant multiplicities are summed exactly.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'native_inputs'))
from b2_schur_complex import character, centralizer, jet_character, multiplicity, partitions, transpose
from orthogonal_glueball_sources import missing_adjoint_trace, missing_vector_trace, missing_diagrams


def lr_tableaux(outer, inner, content):
    """Literal LR tableaux, in top-to-bottom/right-to-left lattice order."""
    cells = [(row, column) for row, size in enumerate(outer)
             for column in reversed(range(inner[row] if row < len(inner) else 0, size))]
    if len(cells) != sum(content):
        return []
    values = {}
    used = [0] * len(content)
    answers = []

    def visit(position):
        if position == len(cells):
            answers.append([values[cell] for cell in cells])
            return
        row, column = cells[position]
        for index in range(len(content)):
            if used[index] == content[index]:
                continue
            value = index + 1
            if (row, column + 1) in values and value > values[row, column + 1]:
                continue
            if (row - 1, column) in values and value <= values[row - 1, column]:
                continue
            used[index] += 1
            if all(used[i] >= used[i + 1] for i in range(len(used) - 1)):
                values[row, column] = value
                visit(position + 1)
                del values[row, column]
            used[index] -= 1

    visit(0)
    return answers


def inventory():
    # The two dotted odd species give Schur(2^6), and the three scalar
    # flavours give Schur(4,4,4), in the gauge tensor slots.
    inner, content = (2,) * 6, (4,) * 3
    result = []
    for ascending in partitions(sum(inner) + sum(content)):
        outer = tuple(reversed(ascending))
        if len(outer) < len(inner) or len(outer) > len(inner) + len(content):
            continue
        if any(size < inner[i] for i, size in enumerate(outer[:len(inner)])):
            continue
        if outer[0] > inner[0] + content[0]:
            continue
        tableaux = lr_tableaux(outer, inner, content)
        if tableaux:
            result.append({'ordinary_gauge_partition': outer,
                           'Taylor_diagram': transpose(outer),
                           'multiplicity': len(tableaux),
                           'LR_tableaux_reading_words': tableaux})
    return result


def clear_character_caches():
    for function in (character, missing_adjoint_trace, missing_vector_trace):
        function.cache_clear()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (2147483648, 2147483648))
    resource.setrlimit(resource.RLIMIT_CPU, (180, 185))
    cpu, wall = time.process_time(), time.monotonic()
    receipt = {'registration_commit': '9e34a8844efccbfb967e6f2f689fef9368caf2ad',
               'status': 'started', 'complete_first_image_decision': False,
               'group': 'SO(19)', 'native_weight_dotted_first': [6, 6, 4, 4, 4],
               'LR_factors': [[2] * 6, [4, 4, 4]],
               'limits': {'cpu_soft_seconds': 180, 'cpu_hard_seconds': 185,
                          'address_space_bytes': 2147483648},
               'inventory': [], 'completed_lengths': []}

    def save():
        receipt.update({'cpu_seconds': time.process_time() - cpu,
                        'wall_seconds': time.monotonic() - wall,
                        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
        args.out.write_text(json.dumps(receipt, indent=2) + '\n')

    def stop(signum, frame):
        receipt['status'] = 'stopped_cpu_limit'
        save()
        raise SystemExit(124)

    signal.signal(signal.SIGXCPU, stop)
    save()
    try:
        receipt['inventory'] = inventory()
        save()
        print('Complete LR types:', len(receipt['inventory']), flush=True)
        for length in (24, 23):
            traces = {cycles: missing_adjoint_trace(cycles, 19)
                      for cycles in partitions(length)}
            encoded_traces = [[list(cycles), value] for cycles, value in sorted(traces.items())]
            clear_character_caches()
            total = 0
            for row in receipt['inventory']:
                shape = tuple(row['Taylor_diagram'])
                dimension = multiplicity(shape, length, lambda cycles: traces[cycles])
                row.setdefault('finite_relation_dimensions', {})[str(length)] = dimension
                total += row['multiplicity'] * dimension
                print(length, shape, dimension, flush=True)
            receipt['completed_lengths'].append({
                'length': length, 'total_full_spin_flavour_singlet_relations': total,
                'complete_cycle_type_count': len(traces),
                'nonzero_cycle_type_count': sum(bool(value) for value in traces.values()),
                'exact_character_table_sha256': sha256(json.dumps(encoded_traces, separators=(',', ':')).encode()).hexdigest(),
                'exact_character_table': encoded_traces
            })
            save()
            clear_character_caches()
        receipt['status'] = 'complete_exact_Taylor_inventory'
        save()
        print(json.dumps({key: value for key, value in receipt.items()
                          if key not in ('inventory', 'completed_lengths')}), flush=True)
    except Exception as error:
        receipt['status'] = 'stopped_exception'
        receipt['exception'] = {'type': type(error).__name__, 'message': str(error)}
        save()
        raise


if __name__ == '__main__':
    main()
