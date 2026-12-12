"""Independent receipt, SO detector and exhaustive order audit of F-B07.

The orthogonal test uses the fixed direct coefficient functionals on the
probe determinant.  It constructs no harmonic or cochain projection.
The symplectic native minors are replayed separately by replay_transfer_sp.py.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PACKET = ROOT / 'algorithms/transfer_20261212'


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dot(row, column):
    return sum(a*b for a, b in zip(row, column))


def git_bytes(commit, path):
    return subprocess.check_output(['git', 'show', f'{commit}:{path}'], cwd=ROOT)


def eligibility(source):
    freeze = 'fc1535f2435920200f2cb27b77cf880d38296c1e'
    disclosure = 'e372f0d2a1e14515299e1a5c455d061bbe29fc4b'
    protocol = 'cde4e5b59cc3a3af8224fe38805447a410c0d26a'
    previous = '15da754de5c0db94a3d17b5f3c6d97e69915efb5'
    subprocess.run(['git', 'merge-base', '--is-ancestor', freeze, disclosure], cwd=ROOT, check=True)
    frozen = {}
    for path, expected in source['sources'].items():
        if path.endswith('/libpaths.so'):
            continue
        data = git_bytes(freeze, path)
        assert data == (ROOT/path).read_bytes()
        assert sha256(data).hexdigest() == expected
        frozen[path] = expected
    assert git_bytes(freeze, 'algorithms/transfer_20261212/SOURCE.json') == (PACKET/'SOURCE.json').read_bytes()
    for slot in range(3):
        path = f'algorithms/transfer_20261212/TASK-{slot}.json'
        assert git_bytes(disclosure, path) == (ROOT/path).read_bytes()
        task = read(ROOT/path)
        draw = bytes.fromhex(task['draw'])
        assert len(draw) == 16 and task['slot'] == slot
        if slot < 2:
            dimension = 50+32*slot+2*(draw[0] % 16)
            assert task['defining_dimension'] == dimension
            assert task['flavour_total'] == dimension+3 and task['Y'] == dimension+2
            assert task['dotted'] == [0, 0]
        else:
            rank = 5+(draw[0] & 1)
            assert task['rank'] == rank
            assert task['flavour_first'] == [2*rank-1, 2, 2, 1, 1]
            assert task['Y'] == 2*rank+3
    original = json.loads(git_bytes(protocol, 'research-roadmap/lbt-gpt-benchmark/benchmark.json'))
    original_tests = {}
    def collect(value):
        if isinstance(value, dict):
            if value.get('id') in ('B06', 'B07'):
                original_tests[value['id']] = value
            for child in value.values():
                collect(child)
        elif isinstance(value, list):
            for child in value:
                collect(child)
    collect(original)
    current = read(ROOT/'research-roadmap/unified/source-tests.json')
    for name, test in original_tests.items():
        for field in ('scope', 'acceptance', 'protocols', 'required_artifact'):
            assert current['F-'+name][field] == test[field]
        assert current['F-'+name]['original_dependencies'] == test['dependencies']
    assert set(original_tests) == {'B06', 'B07'}
    prior = {}
    for path in ('algorithms/symplectic_family_20261204/README.md',
                 'algorithms/sp4_discovery_20261204/README.md',
                 'algorithms/sp4_discovery_20261204/novelty_review.json'):
        prior[path] = sha256(git_bytes(previous, path)).hexdigest()
    return {'protocol_commit': protocol, 'unchanged_source_tests': ['F-B06', 'F-B07'],
            'generic_freeze_commit': freeze, 'disclosure_commit': disclosure,
            'freeze_ancestor_of_disclosure': True, 'source_bytes_present_and_unchanged_at_freeze': frozen,
            'all_disclosed_tasks_equal_published_bytes': True, 'all_draws_follow_frozen_rule': True,
            'prior_inventory_commit': previous, 'prior_exposure_documents': prior,
            'novelty_assessment': 'TRANSFER_REVIEW.md, Immutable eligibility and exposure'}


def so_check(certificate, slot):
    N = certificate['defining_dimension']
    dominant = sorted({tuple(sorted((a, b, N+3-a-b), reverse=True))
                       for a in range(N+4) for b in range(N+4-a)}, reverse=True)
    histogram = Counter()
    first = None
    for a, b, c in dominant:
        eligible = []
        if a % 2 == 0 and b % 2 == 0 and c % 2 == 1 and c > 5 and a-c > 18:
            for m in range(5):
                values = (a-b-4, b-c-m, c-1)
                if all(v >= 0 and v % 2 == 0 for v in values):
                    i, h, s = (v//2 for v in values)
                    if s >= 2:
                        assert 3+6*s+4*h+2*i+2+2*m == N+1
                        eligible.append([m, i, h, s])
        histogram[len(eligible)] += 1
        if len(eligible) == 2 and first is None:
            first = (a, b, c), eligible
    assert len(dominant) == certificate['window']['total']
    assert [histogram[k] for k in range(3)] == certificate['window']['component_histogram']
    weight, rows = first
    assert list(weight)+[0, 0] == certificate['flavour_first']
    assert rows == certificate['detector_rows']
    assert rows[0][0] == 1 and rows[1][0] == 3

    # The probe determinant is f=x_1*x^alpha.  On its relevant coefficients
    # a=[x1^3*x2]f, b=[x1*x2^3]f, c=[x1*x2*x3^2]f, the two original
    # normalized detector values are -(4a+3b+c)/14 and (b-c)/8.
    # These are direct linear functionals, not endomorphisms of a cochain.
    probe_table = []
    for alpha in sorted(((a, b, 3-a-b) for a in range(4) for b in range(4-a)), reverse=True):
        exponents = (alpha[0]+1, alpha[1], alpha[2])
        a, b, c = (int(exponents == target) for target in ((3, 1, 0), (1, 3, 0), (1, 1, 2)))
        values = [Fraction(-(4*a+3*b+c), 14), Fraction(b-c, 8)]
        probe_table.append({'cubic_exponents': alpha, 'detector_values': list(map(str, values))})
    used = certificate['source']['cubic_exponents']
    selected = [[Fraction(entry['detector_values'][row]) for exponents in used
                 for entry in probe_table if list(entry['cubic_exponents']) == exponents]
                for row in range(2)]
    assert selected == [list(map(Fraction, row)) for row in certificate['pairing_matrix']]
    determinant = selected[0][0]*selected[1][1]-selected[0][1]*selected[1][0]
    assert determinant == Fraction(certificate['determinant']) == Fraction(-1, 28)
    inverse_columns = [[Fraction(-7, 2), Fraction(0)], [Fraction(-6), Fraction(8)]]
    for index, column in enumerate(inverse_columns):
        assert [dot(row, column) for row in selected] == [1-index, index]
    assert list(map(Fraction, certificate['source']['inverse_column'])) == inverse_columns[slot]
    assert certificate['axial_casimir'] == (2*slot+1)**2

    mu = [entry-1 for entry in weight] + [0]
    complete_even_shapes = []
    for additions in product(range(3), repeat=4):
        if sum(additions) != 2:
            continue
        shape = [a+b for a, b in zip(mu, additions)]
        if shape == sorted(shape, reverse=True) and all(x % 2 == 0 for x in shape):
            complete_even_shapes.append([x for x in shape if x])
    assert complete_even_shapes == [[weight[0], weight[1], weight[2]-1]]
    assert certificate['first_forbidden_order'] == weight[2]+1 == 8
    for order, target in enumerate(certificate['outgoing'], 1):
        assert target['order'] == order and target['induced_rank'] == 0
        assert target['flavour_first'] == [x-order for x in weight]+[order, order]
        assert target['Y'] == N+3-order == sum(target['flavour_first'])
        if order % 2 == 0:
            assert target['Y'] % 2 == 1
        elif order >= 3:
            assert target['Y'] <= N and target['Y']//2 <= N//2
    assert len(certificate['outgoing']) == 7 and not certificate['incoming_orders']
    return {'N': N, 'dominant_weights': len(dominant), 'histogram': [histogram[k] for k in range(3)],
            'selected_weight': list(weight), 'direct_probe_table': probe_table,
            'joint_matrix': [[str(x) for x in row] for row in selected],
            'common_rank_both_inverse_columns': [[1, 0], [0, 1]],
            'first_target_complete_even_shapes': complete_even_shapes,
            'all_outgoing_orders_checked': 7, 'all_positive_incoming_orders_excluded': True}


def run():
    source = read(PACKET/'SOURCE.json')
    eligible = eligibility(source)
    checked_sources = 0
    for path, expected in source['sources'].items():
        if path.endswith('/libpaths.so'):
            continue
        assert digest(ROOT/path) == expected
        checked_sources += 1
    transcript = read(PACKET/'INTERACTIONS.json')
    assert transcript['human_interventions'] == []
    logs = transcript['commands_and_outputs']
    assert [(x['idx'], x['stage']) for x in logs] == (
        [(i, stage) for stage in ('start', 'disclosure', 'copy') for i in range(3)]
        + [(i, stage) for i in range(3) for stage in ('generation', 'review', 'finish')])
    assert all(row['exit_code'] == 0 for row in logs)
    clocks, certificates, stages, totals = [], [], [], []
    for slot in range(3):
        directory = PACKET/'trials'/str(slot)
        clock = read(directory/'TRIAL.json')
        clocks.append(clock)
        certificate = read(directory/'artifacts/generation/certificate.json')
        certificates.append(certificate)
        assert clock['status'] == 'finished' and clock['resource_compliant']
        assert clock['source_files_unchanged'] and clock['artifacts_unchanged']
        assert clock['generic_commit'] == transcript['generic_commit']
        assert clock['source_manifest_sha256'] == digest(PACKET/'SOURCE.json')
        assert clock['affinity_cores'] == [0, 1, 2, 3]
        assert clock['limits']['worker_memory_bytes']+clock['limits']['controller_memory_bytes'] <= 17179869184
        assert clock['elapsed_wall_ns'] <= 3600000000000
        assert clock['cpu_seconds_charged_upper_bound'] <= 14400
        original = Path(next(iter(clock['artifact_files']))).parents[2]
        for path, expected in clock['artifact_files'].items():
            assert digest(directory/Path(path).relative_to(original)) == expected
        assert (directory/'artifacts/disclosure/TASK.json').read_bytes() == (PACKET/f'TASK-{slot}.json').read_bytes()
        for stage in clock['stages']:
            assert stage == read(directory/'stages'/stage['identifier']/'run_receipt.json')
            assert stage['accepted'] and stage['exit_code'] == 0
            assert stage['violation'] is None and stage['policy_blocks'] == []
            assert not (directory/'stages'/stage['identifier']/'policy.jsonl').read_bytes()
            assert stage['source_files_unchanged'] and stage['prior_artifacts_unchanged']
            stages.append((stage['monotonic_started_ns'], stage['monotonic_started_ns']+stage['wall_ns']))
        actual_bytes = sum(path.stat().st_size for path in directory.rglob('*') if path.is_file())
        totals.append({'slot': slot, 'elapsed_ns': clock['elapsed_wall_ns'],
                       'charged_cpu_seconds': clock['cpu_seconds_charged_upper_bound'],
                       'recorded_workspace_bytes': clock['workspace_bytes'],
                       'actual_workspace_bytes': actual_bytes,
                       'maximum_memory_upper_bound_bytes': max(x['aggregate_RSS_peak_upper_bound_bytes'] for x in clock['stages'])})
    assert max(clock['started_monotonic_ns'] for clock in clocks) < min(clock['task_disclosed_monotonic_ns'] for clock in clocks)
    assert max(clock['stages'][0]['monotonic_started_ns'] for clock in clocks) < min(clock['stages'][1]['monotonic_started_ns'] for clock in clocks)
    stages.sort()
    assert all(left[1] <= right[0] for left, right in zip(stages, stages[1:]))
    copies = [row for row in logs if row['stage'] == 'copy']
    assert len(copies) == 3
    for copy in copies:
        assert 'ulimit -t 1' in copy['cmd'] and 'ulimit -v 1048576' in copy['cmd']
        assert 'taskset -c 0 cat' in copy['cmd']
        assert copy['stdout'] == (PACKET/f"TASK-{copy['idx']}.json").read_text()
    elapsed = max(clock['started_monotonic_ns']+clock['elapsed_wall_ns'] for clock in clocks)-min(clock['started_monotonic_ns'] for clock in clocks)
    cpu = sum(clock['cpu_seconds_charged_upper_bound'] for clock in clocks)+len(copies)
    disk = sum(row['actual_workspace_bytes'] for row in totals)
    peak = max(row['maximum_memory_upper_bound_bytes'] for row in totals)
    assert elapsed == 79888582649 and cpu == 126 and disk == 264938 and peak == 424943616
    assert elapsed < 3600000000000 and cpu < 14400 and disk < 10737418240 and peak < 17179869184
    orthogonal = [so_check(certificate, slot) for slot, certificate in enumerate(certificates[:2])]
    symplectic = certificates[2]
    assert symplectic['flavour_first'] == [9, 2, 2, 1, 1] and symplectic['Y'] == 13
    assert [row[0] for row in symplectic['dimensions']] == [315, 69, 14]
    parent = symplectic['parent']
    assert parent['value'] == -792 and len(parent['pfaffians']) == 135
    assert parent['source_minor']['rank'] == 49
    assert parent['augmented_lower']['rank'] == 19
    assert parent['full_differential']['rank'] == 14
    assert 69-49-19 == 1
    assert [row['rank'] for row in symplectic['incoming_bounds']] == [116, 199]
    assert 315-116-199 == 0
    assert symplectic['second_target'] == [12, 4, 4, 4, 8]
    assert 12-4-8 == 0
    replay = read(HERE/'transfer-sp-review.json')
    assert replay['passed'] and replay['scientific_bytes_identical']
    result = {'passed': True, 'purpose': 'Post-trial independent validation, no new gate credit.',
              'immutable_eligibility_and_freeze': eligible,
              'source_files_authenticated': checked_sources, 'individual_trials': totals,
              'nine_worker_stages_disjoint': True, 'all_clocks_before_any_disclosure': True,
              'all_disclosures_before_any_generation': True,
              'combined_elapsed_ns': elapsed, 'combined_cpu_seconds_including_copies': cpu,
              'combined_workspace_bytes_with_receipts': disk, 'maximum_memory_upper_bound_bytes': peak,
              'orthogonal_direct_checks': orthogonal,
              'symplectic_primitive_multiplicity': 1, 'symplectic_incoming_multiplicity': 0,
              'symplectic_second_target_unaccounted_directions': 0,
              'symplectic_direct_native_replay_passed': True,
              'projection_applied': False,
              'shared_scientific_inputs': ['Full determinant/Pfaffian presentation and boundary-span proofs.',
                  'Frozen orthogonal highest-type source construction; read-only review, not reexecuted.',
                  'Pinned formal page identities, charge laws, symmetries and closed graviton completions.'],
              'pins': {str(path.relative_to(ROOT)): digest(path) for path in
                  [Path(__file__), HERE/'transfer-sp-review.json', PACKET/'SOURCE.json',
                   PACKET/'SO.md', PACKET/'SP.md', PACKET/'NOVELTY.md', PACKET/'REGISTRATION.md',
                   PACKET/'INTERACTIONS.json']}}
    (HERE/'transfer-batch-review.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: result[key] for key in ('passed', 'combined_elapsed_ns',
          'combined_cpu_seconds_including_copies', 'combined_workspace_bytes_with_receipts',
          'symplectic_primitive_multiplicity', 'symplectic_incoming_multiplicity', 'projection_applied')}))


if __name__ == '__main__':
    run()
