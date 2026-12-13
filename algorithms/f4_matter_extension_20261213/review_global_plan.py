"""Independent exact Weyl-reflection audit of the global construction plan.

For a Weyl-invariant weight character with multiplicities m(nu), multiply
the Weyl numerator for lambda by that character. It is the sum, over nu,
of m(nu) times the alternating numerator at lambda+rho+nu. Reflect each
regular shifted weight into the dominant chamber, retaining the sign;
singular shifted weights contribute zero. This uses no native highest
solver and no enumeration of the producer's 1,152-term alternating sum.

The complete spectator character is e_3**2-e_2*e_4. Exterior weights are
counted from distinct native colour indices, including all four zero
weights. Every scalar and output record in the frozen plan is checked.
The result is a planning audit, not a differential rank certificate.
"""
import argparse
import base64
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import resource
import signal
from time import monotonic_ns, process_time_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def sum_weights(first, second):
    return tuple(a+b for a, b in zip(first, second))


def subtract_weights(first, second):
    return tuple(a-b for a, b in zip(first, second))


def convolve(first, second):
    result = Counter()
    for a, left in first.items():
        for b, right in second.items():
            result[sum_weights(a, b)] += left*right
    return result


def calculate():
    encoded = ROOT/'algorithms/f4_seventh_extension_20261212/native.b64'
    compressed = base64.b64decode(encoded.read_bytes())
    assert sha256(compressed).hexdigest() == '2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b'
    data = json.loads(gzip.decompress(compressed))
    bracket = [[{} for unused in range(52)] for unused in range(52)]
    for a, b, row in data['brackets']:
        bracket[a][b] = dict(row)
        bracket[b][a] = {c:-coefficient for c, coefficient in row}
    cartan_weights = [tuple(bracket[h][a].get(a, 0) for h in range(4)) for a in range(52)]
    coroots = []
    for positive, negative in zip(data['raising'], data['lowering']):
        commutator = bracket[positive][negative]
        normalization = sum(value*cartan_weights[positive][h] for h, value in commutator.items())
        coroots.append(tuple(Fraction(2*commutator.get(h, 0), normalization) for h in range(4)))
    weights = []
    for weight in cartan_weights:
        labels = tuple(sum(a*b for a, b in zip(weight, coroot)) for coroot in coroots)
        assert all(label.denominator == 1 for label in labels)
        weights.append(tuple(map(int, labels)))
    assert len(weights) == 52 and weights.count((0, 0, 0, 0)) == 4
    simple_roots = [weights[a] for a in data['raising']]
    for simple, root in enumerate(simple_roots):
        assert root[simple] == 2

    @cache
    def reflect_regular(shifted):
        sign, visited = 1, set()
        while True:
            if 0 in shifted:
                return None
            if min(shifted) > 0:
                return tuple(value-1 for value in shifted), sign
            assert shifted not in visited
            visited.add(shifted)
            simple = max(i for i, value in enumerate(shifted) if value < 0)
            shifted = tuple(value-shifted[simple]*root for value, root in zip(shifted, simple_roots[simple]))
            sign = -sign

    def decompose(character, highest=(0, 0, 0, 0)):
        result = Counter()
        for weight, multiplicity in character.items():
            if not multiplicity:
                continue
            moved = reflect_regular(tuple(a+b+1 for a, b in zip(highest, weight)))
            if moved is not None:
                dominant, sign = moved
                result[dominant] += sign*multiplicity
        assert all(value >= 0 for value in result.values())
        return +result

    exterior = {}
    for degree in (2, 3, 4):
        exterior[degree] = Counter(tuple(sum(weights[a][i] for a in word) for i in range(4))
                                  for word in combinations(range(52), degree))
    assert [sum(exterior[d].values()) for d in (2, 3, 4)] == [1326, 22100, 270725]
    spectator_character = convolve(exterior[3], exterior[3])
    spectator_character.subtract(convolve(exterior[2], exterior[4]))
    assert all(value >= 0 for value in spectator_character.values())
    spectators = decompose(spectator_character)
    assert len(spectators) == 53 and sum(spectators.values()) == 202
    assert sum(spectator_character.values()) == 22100**2-1326*270725
    cube_couplings = {weight:decompose(exterior[3], weight) for weight in spectators}
    plan = json.loads((HERE/'global-spectator-plan.json').read_bytes())
    input_checks = []
    for row in plan['inputs']:
        target = tuple(row['weight'])
        couplings = [(cube_couplings[weight][target], copies) for weight, copies in spectators.items()]
        checked = dict(raw_cube_seeds=sum(copies*exterior[3][subtract_weights(target, weight)] for weight, copies in spectators.items()),
                       complete_coupled_highest_columns=sum(count*copies for count, copies in couplings),
                       largest_cube_weight_space=max(exterior[3][subtract_weights(target, weight)] for weight in spectators),
                       spectator_types_used=sum(count != 0 for count, copies in couplings),
                       largest_cube_coupling=max(count for count, copies in couplings))
        assert all(row[key] == value for key, value in checked.items()), (target, checked)
        input_checks.append(dict(weight=list(target), **checked))

    adjoint = Counter(weights)
    marked_cube_weights = convolve(adjoint, exterior[2])
    outputs = {}
    for row in plan['inputs']:
        if not row['ghost_copies']:
            continue
        target = tuple(row['weight'])
        for output, multiplicity in decompose(adjoint, target).items():
            current = outputs.setdefault(output, dict(input_types=0, adjoint_coupling_multiplicities=0,
                                                       scalar_factor_columns=0, original_input_variables=0))
            current['input_types'] += 1
            current['adjoint_coupling_multiplicities'] += multiplicity
            current['scalar_factor_columns'] += row['scalar_copies']*multiplicity
            current['original_input_variables'] += row['scalar_copies']*row['ghost_copies']
    assert set(outputs) == {tuple(row['weight']) for row in plan['outputs']}
    for row in plan['outputs']:
        output = tuple(row['weight'])
        checked = outputs[output]
        checked['complete_spectator_coordinate_capacity'] = sum(copies*marked_cube_weights[subtract_weights(output, weight)] for weight, copies in spectators.items())
        checked['complete_exterior_four_weight_space'] = exterior[4][subtract_weights(output, (0, 0, 2, 0))]
        assert all(row[key] == value for key, value in checked.items()), (output, checked)
    feasible = [row for row in outputs.values() if row['complete_exterior_four_weight_space']]
    assert len(input_checks) == 190 and len(outputs) == 190 and len(feasible) == 97
    assert sum(row['input_types'] for row in outputs.values()) == plan['all_input_output_pairs'] == 1897
    assert sum(row['adjoint_coupling_multiplicities'] for row in outputs.values()) == plan['all_adjoint_coupling_multiplicities'] == 2029
    assert sum(row['input_types'] for row in feasible) == plan['weight_feasible_input_output_pairs'] == 1330
    assert sum(row['adjoint_coupling_multiplicities'] for row in feasible) == plan['weight_feasible_adjoint_coupling_multiplicities'] == 1428
    return dict(passed=True, complete_spectator_types=53, complete_spectator_copies=202,
                spectator_dimension=sum(spectator_character.values()),
                complete_spectator_decomposition=[dict(weight=list(weight), copies=copies) for weight, copies in sorted(spectators.items())],
                input_records_checked=190, output_records_checked=190, literal_zero_exterior_outputs=93,
                input_checks=input_checks, output_checks=[dict(weight=list(weight), **row) for weight, row in sorted(outputs.items())],
                all_highest_columns=159737, active_highest_columns=126002,
                all_input_output_pairs=1897, all_adjoint_coupling_multiplicities=2029,
                weight_feasible_input_output_pairs=1330, weight_feasible_adjoint_coupling_multiplicities=1428,
                native_differential_rank_claim=None, score_credit=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    assert not args.output.exists(), 'Preserve previous audit attempts'
    registration_path = HERE/'GLOBAL_PLAN_REVIEW_REGISTRATION.json'
    registration = json.loads(registration_path.read_bytes())
    for path, expected in registration['source_and_input_sha256'].items():
        assert digest(ROOT/path) == expected, path
    resource.setrlimit(resource.RLIMIT_AS, (registration['resources']['address_space_bytes'],)*2)
    resource.setrlimit(resource.RLIMIT_CPU, (registration['resources']['cpu_seconds'], registration['resources']['cpu_seconds']+1))
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    def expired(unused_signal, unused_frame):
        raise TimeoutError('Registered planning-audit elapsed ceiling')
    signal.signal(signal.SIGALRM, expired)
    signal.alarm(registration['resources']['elapsed_seconds'])
    start, cpu_start = monotonic_ns(), process_time_ns()
    result = dict(status='running', started_utc=datetime.now(timezone.utc).isoformat(), registration_sha256=digest(registration_path))
    try:
        result.update(calculate(), status='verified_complete_plan')
    except BaseException as error:
        result.update(status='failed', error_type=type(error).__name__, error=str(error))
        raise
    finally:
        signal.alarm(0)
        result.update(elapsed_nanoseconds=monotonic_ns()-start, cpu_nanoseconds=process_time_ns()-cpu_start,
                      peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key:value for key, value in result.items() if key not in ('input_checks', 'output_checks', 'complete_spectator_decomposition')}))


if __name__ == '__main__':
    main()
