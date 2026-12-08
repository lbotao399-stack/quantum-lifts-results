"""Read-only arithmetic and provenance audit of six previously published gates.

This checks pinned receipts and the ledger; it does not rerun native algebra.
Use --repository to read the immutable git blobs instead of cached snapshots.
"""
import argparse
import hashlib
import json
from pathlib import Path
from statistics import median
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parent)
parser.add_argument('--repository', type=Path)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()
manifest = json.loads((args.root / 'sources.json').read_text())
inputs = {}
authenticated = []
for kind in ('inputs', 'proof_documents'):
    for row in manifest[kind]:
        if args.repository:
            data = subprocess.check_output([
                'git', '-C', str(args.repository), 'show',
                row['commit'] + ':' + row['path'],
            ])
        else:
            data = (args.root / row['snapshot']).read_bytes()
        assert len(data) == row['bytes'], row['name']
        assert hashlib.sha256(data).hexdigest() == row['sha256'], row['name']
        blob = b'blob ' + str(len(data)).encode() + b'\0' + data
        assert hashlib.sha1(blob).hexdigest() == row['github_blob'], row['name']
        authenticated.append({k: v for k, v in row.items() if k != 'snapshot'})
        if kind == 'inputs':
            inputs[row['name']] = json.loads(data)

main = inputs['main-ledger.json']
candidate = inputs['candidate-ledger.json']
administrative = {'status', 'assessment', 'evidence', 'next_action', 'receipts',
                  'accepted_date', 'registration', 'reopened_date'}
assert set(main) == set(candidate)
for key in main:
    if key not in {'gates', 'assessment_date', 'priority_queue'}:
        assert main[key] == candidate[key], key
assert len(main['gates']) == len(candidate['gates']) == 67
for first, second in zip(main['gates'], candidate['gates']):
    assert {k: v for k, v in first.items() if k not in administrative} == {
        k: v for k, v in second.items() if k not in administrative
    }, first['id']
for name in ('source-tests.json', 'source-mapping.json', 'baseline-2026-12-04.json'):
    first = next(r for r in manifest['inputs'] if r['name'] == 'main-' + name)
    second = next(r for r in manifest['inputs'] if r['name'] == 'candidate-' + name)
    assert first['github_blob'] == second['github_blob']
    assert first['sha256'] == second['sha256']

main_met = {g['id'] for g in main['gates'] if g['status'] == 'met'}
candidate_met = {g['id'] for g in candidate['gates'] if g['status'] == 'met'}
assert main_met <= candidate_met
for gate in candidate['gates']:
    if gate['status'] == 'met':
        assert set(gate['dependencies']) <= candidate_met, gate['id']
assert sum(g['points'] for g in main['gates'] if g['status'] == 'met') == 55
assert sum(g['points'] for g in candidate['gates'] if g['status'] == 'met') == 66
assert (len(main_met), len(candidate_met)) == (27, 38)
reviewed = ['L-C06', 'L-C08', 'L-B07', 'L-B08', 'L-B09', 'L-D06']
assert set(reviewed) <= candidate_met - main_met

timings = inputs['speed-trials.json']
timing_review = inputs['speed-review.json']
assert len(timings['trials']) == 40
timing_results = []
for group in ('G2', 'Sp3'):
    for old, new in (('direct', 'native'), ('python-check', 'native-control')):
        rows = [r for r in timings['trials']
                if r['group'] == group and r['implementation'] in (old, new)]
        baseline = [r for r in rows if r['implementation'] == old]
        improved = [r for r in rows if r['implementation'] == new]
        assert len(baseline) == len(improved) == 5
        for r in rows:
            assert r['exit'] == 0
            assert r['cpu_us'] == r['user_us'] + r['system_us']
            assert sum(r['stage_cpu_ns'].values()) == 1000 * r['cpu_us']
            assert r['answer_sha256'] == baseline[0]['answer_sha256']
        for bank in (baseline, improved):
            assert len({r['certificate_sha256'] for r in bank}) == 1
        for pair in range(1, 6):
            actual = [r['implementation'] for r in rows if r['pair'] == pair]
            assert actual == ([old, new] if pair % 2 else [new, old])
        values = {
            'reference_median_cpu_us': median(r['cpu_us'] for r in baseline),
            'new_median_cpu_us': median(r['cpu_us'] for r in improved),
            'reference_min_peak_bytes': min(r['peak_rss_bytes'] for r in baseline),
            'new_max_peak_bytes': max(r['peak_rss_bytes'] for r in improved),
        }
        assert 10 * values['new_median_cpu_us'] <= values['reference_median_cpu_us']
        assert values['new_max_peak_bytes'] <= values['reference_min_peak_bytes']
        published = timing_review['groups'][group]['comparisons'][old]
        assert all(values[k] == published[k] for k in values)
        timing_results.append({'group': group, 'baseline': old, **values})

discovery_results = []
for name, expected in (('discovery-su3.json', [60, 60, 60]),
                       ('discovery-su4.json', [9, 9])):
    packet = inputs[name]
    assert packet['independent']['pages'] == expected
    assert packet['native_result_sha256'] == packet['trace_result_sha256']
    assert packet['native_result_sha256'] == packet['independent']['result_sha256']
    assert packet['interrupted']['exit'] == -15
    assert len(packet['rejected_corruptions']) == 4
    discovery_results.append({
        'group': packet['group'], 'complete_page_dimensions': expected,
        'native_formal_entries': packet['independent']['native_formal_matrix_entries'],
        'independent_pairings': packet['independent']['independent_page_pairings'],
        'interruption_and_restart_receipts_consistent': True,
        'rejected_corruptions': sorted(packet['rejected_corruptions']),
    })

census_results = []
for name in ('census-Sp3.json', 'census-G2.json'):
    packet = inputs[name]
    expected_weights = {(a, b, 15-a-b) for a in range(16) for b in range(a+1)
                        if 0 <= 15-a-b <= b}
    assert {tuple(c['weight']) for c in packet['columns']} == expected_weights
    assert len(packet['columns']) == 27
    weighted = {k: 0 for k in packet['totals']}
    nonempty = nonzero = highest = 0
    for column in packet['columns']:
        a, b, c = column['weight']
        numerator = (a-b+1) * (b-c+1) * (a-c+2)
        assert numerator % 2 == 0
        dimension = numerator // 2
        assert dimension == column['flavour_dimension']
        assert [r['spin'] for r in column['ranks']] == list(range(11))
        for row in column['ranks']:
            assert row['cochains'] - row['incoming'] - row['outgoing'] == row['cohomology']
            assert row['proper_products'] == row['cohomology']
            assert row['cartan_rank'] + row['kernel'] == row['cohomology']
            nonempty += row['cochains'] > 0
            nonzero += row['cohomology'] > 0
            highest += row['cohomology']
            for key in weighted:
                weighted[key] += dimension * row[key]
    assert weighted == packet['totals']
    assert (nonempty, nonzero, highest) == (
        packet['nonempty_blocks'], packet['nonzero_cohomology_blocks'],
        packet['highest_cohomology'])
    assert packet['fortuitous_quotient'] == packet['proper_product_quotient'] == 0
    census_results.append({'group': packet['group'], 'weight_spin_entries': 297,
                           'nonempty_blocks': nonempty, 'weighted_totals': weighted})

family = inputs['new-family-review.json']
comparison = inputs['new-family-comparison.json']
assert sum(r['finite'] for r in family['target_frames']) == 4542
assert all(r['determinant'] % family['prime'] for r in family['target_frames'])
assert (family['trace_terms'], family['unreduced_terms'], family['diagonal_coefficients']) == (11758, 8016, 24)
assert family['highest_weight']
assert sum(comparison['component_dimensions'].values()) == 64
assert comparison['direct_native_matches'] == []
assert len(comparison['derived_slot_matches']) == 20
classification = inputs['rank-classification.json']
rank_results = []
for colours, row in classification['colours'].items():
    answer = row['dimensions'][1] - sum(row['ranks'])
    assert answer == row['cohomology'] == row['primitive']
    assert answer == int(colours == '4')
    rank_results.append({'colours': int(colours), 'dimensions': row['dimensions'],
                         'ranks': row['ranks'], 'primitive_multiplicity': answer})
assert classification['two_colour_negative_dimension'] == 0
assert classification['stable_from_colours'] == 7
assert classification['colours']['7']['dimensions'] == classification['stable_dimensions']
assert classification['stable_cohomology'] == 0
assert classification['held_out_predictions'] == [
    {'colours': n, 'negative_middle_cohomology': 0} for n in (5, 6, 7)]

order = inputs['order-five-review.json']
assert (order['columns'], order['original_rows'], order['modular_rank'],
        order['rational_nullity']) == (3936, 100524, 3906, 30)
assert order['columns'] - order['modular_rank'] == order['rational_nullity']
assert [r['order'] for r in order['suffixes']] == list(range(6))
assert all(r['variables'] - r['rank'] == r['free'] for r in order['suffixes'])
assert order['terminal_class_dimensions'] == [1] * 6
assert order['formal_nonzero_coefficients'] == 2024838

history = json.loads((args.root / 'score-history.json').read_text())
assert len(history['scorecard_changes']) == 29
for row in history['records']:
    if args.repository:
        data = subprocess.check_output(['git', '-C', str(args.repository),
                                        'show', row['commit'] + ':' + row['path']])
    else:
        data = (args.root / row['snapshot']).read_bytes()
    assert len(data) == row['bytes']
    assert hashlib.sha256(data).hexdigest() == row['sha256']
    assert hashlib.sha1(b'blob ' + str(len(data)).encode() + b'\0' + data).hexdigest() == row['github_blob']
    assert ('**' + str(row['score']) + '/100**') in data.decode()
first62 = next(r for r in history['records'] if r['key'] == 'first62')
prior62 = next(r for r in history['records'] if r['key'] == 'before62')
change62 = next(r for r in history['scorecard_changes'] if r['commit'] == first62['commit'])
assert change62['parents'] == [prior62['commit']]
assert (prior62['score'], first62['score']) == (61, 62)

result = {
    'schema': 'six-gate-public-proof-receipt-audit-v1',
    'passed': True,
    'reviewed_gates': reviewed,
    'scope': 'Independent published-proof and exact-receipt audit. The executed script authenticates source bytes and recomputes arithmetic, coverage and ledger constraints. No fresh native billion-entry replay, fresh CPU experiment or independent reconstruction of all published minor entries is claimed.',
    'candidate_ledger_historical_total': {'points': 66, 'met': 38, 'total_gates': 67},
    'all_newly_met_candidate_gates': sorted(candidate_met - main_met),
    'no_changed_scientific_gate_fields': True,
    'unchanged_fields': ['title', 'scope', 'points', 'source_tests', 'dependencies', 'tracks', 'protocols', 'caps', 'baseline_score', 'baseline_commit', 'source_mapping', 'source_tests_file', 'baseline_file'],
    'all_candidate_dependencies_met': True,
    'G02_is_not_accepted_by_this_review': True,
    'parent_reported_G02_issue': 'The separate calibration review found a false-positive threshold of 1/20 against the immutable required 1/100. This six-gate audit supplies no waiver or G02 acceptance.',
    'arithmetic_if_only_G02_revoked': {'points': 65, 'met': 37},
    'CPU_and_memory_checks': timing_results,
    'candidate_free_discovery': discovery_results,
    'complete_level30_arithmetic': census_results,
    'new_family_receipt': {'trace_terms': 11758, 'finite_target_dimensions': 4542, 'nonzero_diagonal_coefficients': 24, 'multiplet_dimension': 64, 'matching_auxiliary_slots_retained': 20},
    'rank_classification': rank_results,
    'fifth_order_receipt': {'variables': 3936, 'equations': 100524, 'rank': 3906, 'full_kernel': 30, 'all_six_suffix_checks': True, 'independently_reported_native_coefficients': 2024838},
    'authenticated_public_score_history': history,
    'authenticated_sources': authenticated,
    'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'source_manifest_sha256': hashlib.sha256((args.root / 'sources.json').read_bytes()).hexdigest(),
    'executed_command': 'python3 verify_arithmetic.py --out review.json',
    'replay_from_git_command': 'python3 verify_arithmetic.py --repository /path/to/full/public/clone --out /tmp/six-gate-review.json',
}
assert sum(g['points'] for g in candidate['gates']
           if g['status'] == 'met' and g['id'] != 'L-G02') == 65
args.out.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({'passed': True, 'reviewed_gates': reviewed,
                  'historical_candidate_points': 66,
                  'points_after_only_G02_revocation': 65}))
