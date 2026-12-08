"""Execute the frozen highest-primitive controls and separate literal replay."""
from itertools import product
import hashlib
import json
from pathlib import Path
import resource
import time

import identity_source as source
import highest_preimage
from sp3_verify import q_literal, raising_literal

HERE = Path(__file__).resolve().parent


def run():
    native = source.native
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    cases = []
    alphabet = [(a, b, tuple(t)) for a, b, t in json.loads(
        (HERE / 'PREIMAGE_CONTROL_REGISTER.json').read_text())['native_controls']['alphabet']]
    for length in (2, 3):
        for letters in product(alphabet, repeat=length):
            sign, word = native.canonical((letters,))
            if not sign:
                continue
            weight = (sum(x[0] for x in letters), sum(x[1] for x in letters)) + tuple(
                sum(i in x[2] for x in letters) for i in range(3))
            if not (weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]):
                continue
            target = dict(native.differential(word))
            if not target:
                continue
            projected = highest_preimage.highest({word: 1}, weight, native)
            projected_target = highest_preimage.highest(target, weight, native)
            assert q_literal(projected) == projected_target
            assert highest_preimage.highest(projected, weight, native) == projected
            assert all(not raising_literal(projected, op) for op in (1, 2, 3))
            assert all(not raising_literal(projected_target, op) for op in (1, 2, 3))
            cases.append({'weight': weight, 'source_terms': len(projected),
                          'target_terms': len(projected_target)})
            if len(cases) == 12:
                break
        if len(cases) == 12:
            break
    assert len(cases) == 12
    work = HERE / 'controls/positive-quotient'
    target = source.decode(json.loads((work / 'relation.json').read_text())['polynomial'])
    primitive = source.decode(json.loads((work / 'preimage-attempt1.json').read_text())['primitive'])
    projected = highest_preimage.primitive(primitive, target, (3, 3, 5, 0, 0), native)
    assert q_literal(projected) == target
    assert all(not raising_literal(projected, op) for op in (1, 2, 3))
    result = {'schema': 'scale-preserving-highest-primitive-control-v1', 'passed': True,
              'generic_cases': cases, 'primitive': source.encode(projected),
              'primitive_terms': len(projected), 'target_terms': len(target),
              'independent_literal_Q0_equal': True, 'independent_all_raising_zero': True,
              'wall_ns': time.monotonic_ns() - start, 'CPU_ns': time.process_time_ns() - cpu,
              'peak_rss_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'source_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in (Path(__file__), HERE / 'highest_preimage.py',
                            HERE / 'HIGHEST_PREIMAGE_CONTROL_REGISTER.json')},
              'prior_driver_failure': 'highest-preimage-driver-failure.json'}
    (work / 'highest-preimage.json').write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key not in ('primitive', 'generic_cases')}))
    return result


if __name__ == '__main__':
    run()
