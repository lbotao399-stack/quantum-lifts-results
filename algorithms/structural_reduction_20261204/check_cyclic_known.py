"""Known-panel controls for cyclic transfer and exact repeated-path factorials."""
from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
import argparse
import json
import resource
import time

from bootstrap import ORIGINAL
from dressed_relations import core_specs, ENCODED_S, ORDERED_S
from cyclic_relations import CyclicDressedRelation
from orthogonal_glueball_second_sources import Relation
from terminal_commutators import words


def old_marked(power, spec):
    extra = power - 6
    if spec['pattern'] == ('closed',):
        changed = dict(spec, pattern=('pm',) * extra, indices=())
        return Relation(power - 1, changed), True
    return Relation(power, dict(spec, pattern=tuple(spec['pattern']) + ('pm',) * extra)), False


def run(out):
    started, cpu = time.monotonic(), time.process_time()
    control_path = ORIGINAL / 'second-native-11.json'
    dual = json.loads(control_path.read_text())
    basis = words((4, 4, 2, 2, 2))
    raw_words = [tuple(tuple(trace) for trace in word) for word, _ in dual['scores']]
    checks, digest, rows = 0, sha256(), []
    for index, spec in enumerate(core_specs()):
        old, new = Relation(6, spec), CyclicDressedRelation(6, spec)
        selected = []
        for j, word in enumerate(basis):
            a, b = old.cartan(word), new.cartan(word)
            assert a == b, ('p6_cartan', index, j, a, b)
            checks += 1
            digest.update((json.dumps([6, index, j, str(a)]) + '\n').encode())
            if a and len(selected) < 3:
                selected.append(j)
        selected = sorted(set(selected + [0, len(basis) - 1]))
        raw_selected = []
        for j, word in enumerate(raw_words):
            value = new.coefficient(word)
            if value and len(raw_selected) < 3:
                raw_selected.append(j)
        raw_selected = sorted(set(raw_selected + [0, len(raw_words) - 1]))
        old.clear()
        new.clear()
        for power in (7, 8):
            extra = power - 6
            old, closed = old_marked(power, spec)
            new = CyclicDressedRelation(power, spec)
            for j in selected:
                word = basis[j] + (ORDERED_S,) * extra
                a, b = old.cartan(word), new.cartan(word)
                if closed:
                    a = sum(2 * old.cartan(word[:k] + ((0, 0) + value[2:],) + word[k + 1:])
                            for k, value in enumerate(word) if value[:2] == (1, 1))
                assert a == factorial(extra) * b, ('dressed_cartan', power, index, j, a, b)
                checks += 1
                digest.update((json.dumps([power, index, 'cartan', j, str(a), str(b)]) + '\n').encode())
            for j in raw_selected:
                word = raw_words[j] + (ENCODED_S,) * extra
                if closed:
                    if ENCODED_S not in word:
                        a = 0
                    else:
                        reduced = list(word)
                        reduced.remove(ENCODED_S)
                        a = old.coefficient(tuple(reduced))
                else:
                    a = old.coefficient(word)
                b = new.coefficient(word)
                assert a == factorial(extra) * b, ('dressed_raw', power, index, j, a, b)
                checks += 1
                digest.update((json.dumps([power, index, 'raw', j, str(a), str(b)]) + '\n').encode())
            old.clear()
            new.clear()
        rows.append({'index': index, 'cartan_control_coordinates': selected,
                     'raw_control_words': raw_selected})
        print('Cyclic/repeated-marker known control', index + 1, 'of', len(core_specs()), flush=True)
    result = {'passed': True, 'development_control_only': True,
              'powers': [6, 7, 8], 'known_controls_only': True,
              'coefficient_checks': checks, 'all_56_cores': True,
              'complete_p6_cartan_coordinates': len(basis),
              'marked_to_unmarked_factor': '(power-6)! exactly; no native cochain rescaling',
              'published_control_sha256': sha256(control_path.read_bytes()).hexdigest(),
              'comparison_sha256': digest.hexdigest(), 'rows': rows,
              'source_sha256': {name: sha256((Path(__file__).parent / name).read_bytes()).hexdigest()
                                for name in ('dressed_relations.py', 'cyclic_relations.py', 'check_cyclic_known.py')},
              'wall_seconds': time.monotonic() - started,
              'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'new_harder_task_computed': False, 'performance_gate_claim': False}
    Path(out).write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.out)
