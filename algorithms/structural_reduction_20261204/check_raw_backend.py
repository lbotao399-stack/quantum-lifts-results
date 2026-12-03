"""Independent bulk-state backend and known-source coefficient controls."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import sys
import time

from bootstrap import ORIGINAL, HERE
from dressed_relations import DressedRelation, core_specs, ENCODED_S, ORDERED_S
from cyclic_relations import CyclicDressedRelation
from raw_backend import IndependentDressedRelation, compile_backend, STATS
from source import Source, source_record
from orthogonal_glueball_first_pair import PfaffianCoefficient, PHI, GHOSTS
from orthogonal_glueball_second_pair import S
from terminal_commutators import words


def run(work):
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    started, cpu = time.monotonic(), time.process_time()
    compilation = compile_backend(work)
    control_path = ORIGINAL / 'second-native-11.json'
    dual = json.loads(control_path.read_text())
    raw_words = [tuple(tuple(trace) for trace in word) for word, _ in dual['scores']]
    basis = words((4, 4, 2, 2, 2))
    digest = sha256()
    raw_checks = coefficients = 0
    for index, spec in enumerate(core_specs()):
        for power in (6, 7, 8):
            old, fast = DressedRelation(power, spec), IndependentDressedRelation(power, spec)
            primary = CyclicDressedRelation(power, spec)
            # Every native word length present in the full published dual,
            # with deterministic representatives and every native path tile.
            traces = sorted({trace for word in raw_words for trace in word} | set(old.catalog))
            selected = sorted(set(traces[:8] + traces[-8:] + list(old.catalog)))
            for trace in selected:
                a, b = old.raw(trace), fast.raw(trace)
                assert a == b, ('raw_state', index, power, trace, a, b)
                raw_checks += 1
                digest.update((json.dumps([index, power, trace, sorted((list(k), str(v)) for k, v in a.items())]) + '\n').encode())
            for j in (0, len(raw_words) // 2, len(raw_words) - 1):
                word = raw_words[j] + (ENCODED_S,) * (power - 6)
                a, b = fast.coefficient(word), primary.coefficient(word)
                assert a == b, ('literal_vs_cyclic', index, power, j, a, b)
                coefficients += 1
            for j in (0, len(basis) // 2, len(basis) - 1):
                word = basis[j] + (ORDERED_S,) * (power - 6)
                a, b = fast.commuting_coefficient(word), primary.commuting_coefficient(word)
                assert a == b, ('literal_vs_binomial', index, power, j, a, b)
                coefficients += 1
            old.clear()
            fast.clear()
            primary.clear()
        print('Independent raw-state control', index + 1, 'of', len(core_specs()), flush=True)

    sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
    from so11_algebra import natural_leading_terms
    packet_path = HERE.parent / 'native_solver_20261204/certificates/so11/certificate.json'
    packet = json.loads(packet_path.read_text())
    source_words = set()
    for record in packet['contractions']['contraction_rows'][:12]:
        parent = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                       for trace in record['parent'])
        source_words.update(natural_leading_terms(parent))
    source_words = sorted(source_words)
    selected = source_words[:32] + source_words[-32:]
    source_checks = 0
    nonzero = 0
    for power in (6, 7, 8):
        record = source_record(power, power + 5)
        primary = Source(record)
        independent = IndependentDressedRelation(power, {'pattern': (), 'indices': (),
                                                         'plus': (0, 1, 2), 'minus': (0, 1, 2)})
        independent.project = PfaffianCoefficient(3, power - 6)
        independent.pf_degree = power + 9
        for word in selected:
            word = word + (S,) * (power - 6)
            encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in trace) for trace in word)
            a = primary.coefficient(word)
            b = primary.binomial_original_coefficient(word)
            c = primary.literal_original_coefficient(word)
            d = independent.coefficient(encoded)
            assert a == b == c == d, ('source', power, word, a, b, c, d)
            source_checks += 1
            nonzero += bool(a)
            digest.update((json.dumps([power, word, str(a)]) + '\n').encode())
        independent.clear()
        print('Complete source-oracle known control', power, flush=True)
    result = {'passed': True, 'development_control_only': True,
              'powers': [6, 7, 8], 'new_harder_task_computed': False,
              'raw_state_checks': raw_checks, 'coefficient_checks': coefficients,
              'four_way_source_checks': source_checks, 'nonzero_source_checks': nonzero,
              'source_control_input_sha256': sha256(packet_path.read_bytes()).hexdigest(),
              'source_input_purpose': 'Already-published p6 inverse-column control words only; never a final constructor input.',
              'comparison_sha256': digest.hexdigest(), 'backend': compilation, 'backend_stats': STATS,
              'wall_seconds': time.monotonic() - started, 'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'source_sha256': {name: sha256((HERE / name).read_bytes()).hexdigest()
                                for name in ('source.py', 'dressed_relations.py', 'cyclic_relations.py',
                                             'raw_backend.py', 'raw_pfaffian.cpp', 'check_raw_backend.py')}}
    (work / 'receipt.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    run(args.work)
