"""Complete already-published power-six coefficient control; no new tasks."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import time

from bootstrap import ORIGINAL
from dressed_relations import DressedRelation, core_specs
from orthogonal_glueball_second_sources import Relation
from terminal_commutators import words


def run(out):
    started = time.monotonic()
    cpu = time.process_time()
    # This is explicitly a development comparison against the published
    # panel dual, never an input to a generative final task.
    path = ORIGINAL / 'second-native-11.json'
    dual = json.loads(path.read_text())
    ordered = words((4, 4, 2, 2, 2))
    scores = [(tuple(tuple(trace) for trace in word), Fraction(c))
              for word, c in dual['scores']]
    digest = sha256()
    records = []
    for index, spec in enumerate(core_specs()):
        old, new = Relation(6, spec), DressedRelation(6, spec)
        assert old.pf_degree == new.pf_degree
        for word in ordered:
            a = old.commuting_coefficient(word)
            b = new.commuting_coefficient(word)
            assert a == b, ('ordered', index, word, a, b)
            digest.update((json.dumps([index, word, str(a)]) + '\n').encode())
        first = second = Fraction()
        for word, weight in scores:
            a = old.coefficient(word)
            b = new.coefficient(word)
            assert a == b, ('raw', index, word, a, b)
            first += weight * a
            second += weight * b
            digest.update((json.dumps([index, word, str(a)]) + '\n').encode())
        assert first == second
        records.append({'index': index, 'pfaffian_degree': new.pf_degree,
                        'ordered_coordinates': len(ordered), 'raw_coefficients': len(scores),
                        'second_pairing': str(second)})
        old.clear()
        new.clear()
        print('Complete native coefficient control', index + 1, 'of', len(core_specs()), flush=True)
    result = {'passed': True, 'development_control_only': True,
              'power': 6, 'colours': 11,
              'published_control_input': str(path.relative_to(ORIGINAL.parents[1])),
              'published_control_sha256': sha256(path.read_bytes()).hexdigest(),
              'complete_rows': len(records),
              'complete_ordered_coefficient_checks': len(records) * len(ordered),
              'complete_raw_coefficient_checks': len(records) * len(scores),
              'comparison_sha256': digest.hexdigest(), 'records': records,
              'source_sha256': sha256((Path(__file__).parent / 'dressed_relations.py').read_bytes()).hexdigest(),
              'wall_seconds': time.monotonic() - started,
              'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'new_harder_task_computed': False,
              'performance_gate_claim': False}
    Path(out).write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.out)
