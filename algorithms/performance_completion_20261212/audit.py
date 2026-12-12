"""Independent arithmetic and exact-orbit audit of the existing PR16 evidence.

This program reads archived outputs. It does not execute a solver, a projector,
or a timing experiment. The separate source checkers authenticate the native
input and source manifests; this checker does not import their arithmetic.
"""
from __future__ import annotations

import argparse
import base64
from collections import defaultdict
from decimal import Decimal, ROUND_CEILING
from fractions import Fraction
import gzip
import hashlib
import io
import json
import lzma
from pathlib import Path
import re
from statistics import median
import tarfile

ROOT = Path(__file__).resolve().parents[2]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def compressed_json(path):
    raw = Path(path).read_bytes()
    if str(path).endswith('.b64'):
        raw = base64.b64decode(raw)
    return json.loads(gzip.decompress(raw))


def panel():
    folder = ROOT / 'algorithms/full_panel_evidence_20261212'
    index = read(folder / 'index.json')
    encoded = []
    for i, (length, digest) in enumerate(index['parts']):
        part = (folder / f'part{i:03}.xz.b64').read_bytes()
        assert len(part) == length and sha(part) == digest
        encoded.append(part)
    zipped = base64.b64decode(b''.join(b''.join(encoded).split()), validate=True)
    assert len(zipped) == index['bytes'] and sha(zipped) == index['sha256']
    payload = lzma.decompress(zipped)
    assert sha(payload) == index['archive_sha256']
    with tarfile.open(fileobj=io.BytesIO(payload)) as archive:
        contents = {}
        for entry in archive:
            name = Path(entry.name)
            assert entry.isfile() and not name.is_absolute() and '..' not in name.parts
            assert entry.name not in contents
            contents[entry.name] = archive.extractfile(entry).read()
    assert len(contents) == index['files']
    records = {}
    for name, raw in contents.items():
        if not name.endswith('/receipt.json') or len(Path(name).parts) != 2:
            continue
        key = name.split('/')[0]
        row = json.loads(raw)
        assert sha(contents[key + '/execution.log']) == row['log_sha256']
        if row['status'] != 'passed':
            assert key in ('A1', 'A2') and row['status'] == 'failed'
            assert b'SFT_STRAIGHTENING.md' in contents[key + '/execution.log']
            continue
        assert row['exit_code'] == 0
        assert row['cpu_ns'] == row['user_ns'] + row['system_ns'] > 0
        assert all(row[k] % 1000 == 0 for k in ('cpu_ns', 'user_ns', 'system_ns'))
        assert row['rss_sample_peak_bytes'] == sum(x[1] for x in row['concurrent_at_peak'])
        assert 0 < row['largest_individual_sample_bytes'] <= row['rss_sample_peak_bytes']
        assert row['wait4_hwm_bytes'] > 0 and len(row['affinity']) == 1
        inventories = json.loads(contents[key + '/inventory.json'])
        assert sha(json.dumps(inventories, sort_keys=True).encode()) == row['artifacts_digest']
        prefix = key + '/work/'
        for file, data in contents.items():
            if file.startswith(prefix):
                assert inventories[file[len(prefix):]] == sha(data)
        records[key] = row
    assert len(records) == 33 and 'A3/CANCELLED.txt' in contents
    occupancy = defaultdict(list)
    for key, row in records.items():
        occupancy[row['affinity'][0]].append((row['unix_ns'], row['unix_ns'] + row['wall_ns'], key))
    for intervals in occupancy.values():
        intervals.sort()
        assert all(a[1] <= b[0] for a, b in zip(intervals, intervals[1:]))
    result = {}
    for group in ('Sp3', 'SU3', 'SO11'):
        candidates = [row for key, row in records.items()
                      if row['group'] == group and row['engine'] == 'candidate' and key[0] != 'Q']
        references = defaultdict(list)
        for row in records.values():
            if row['group'] == group and row['engine'] != 'candidate':
                references[row['engine']].append(row)
        assert len(candidates) == 3
        for rows in [candidates, *references.values()]:
            assert sorted(x['replicate'] for x in rows) == [1, 2, 3]
        reference_cpu = min(median(x['cpu_ns'] for x in rows) for rows in references.values())
        candidate_cpu = median(x['cpu_ns'] for x in candidates)
        reference_memory = min(x['largest_individual_sample_bytes']
                               for rows in references.values() for x in rows)
        candidate_memory = max(x['wait4_hwm_bytes'] for x in candidates)
        assert all(len(x['concurrent_at_peak']) == 1 for x in candidates)
        assert 100 * candidate_cpu <= reference_cpu
        assert 10 * candidate_memory <= reference_memory
        result[group] = dict(reference_cpu_ns=reference_cpu, candidate_cpu_ns=candidate_cpu,
                             cpu_slack_at_factor_100_ns=reference_cpu - 100 * candidate_cpu,
                             reference_memory_lower_bytes=reference_memory,
                             candidate_memory_upper_bytes=candidate_memory,
                             memory_slack_at_factor_10_bytes=reference_memory - 10 * candidate_memory,
                             complete_recorded_runs=len(candidates) + sum(map(len, references.values())))
    return dict(archive_sha256=index['archive_sha256'], archived_successes=len(records),
                scored_comparison_runs=30, retained_earlier_candidate_runs=3, groups=result)


def costs(data):
    end = 0
    upper = 0
    nanoseconds = 0
    rounded_upper = 0
    for item in data['calls']:
        assert end <= item['start_ns'] <= item['stop_ns']
        end = item['stop_ns']
        assert item['wait_status'] == 0
        assert sha(item['log'].encode()) == item['output_sha256']
        assert len(item['affinity']) == 1
        compiler = item['argv'][0] == 'g++'
        concurrent = (2 if '-c' in item['argv'] else 4) if compiler else 1
        upper = max(upper, (concurrent * item['rss_child_KiB'] + item['rss_controller_KiB']) * 1024 + 33554432)
        raw = (Decimal(str(item['user'])) + Decimal(str(item['system']))) * 1000000000
        conservative = int(raw.to_integral_value(rounding=ROUND_CEILING)) + 1000000000
        assert abs(conservative - item['cpu_ns_charged']) <= 2
        rounded_upper += max(conservative, item['cpu_ns_charged'])
        nanoseconds += item['cpu_ns_charged']
    return dict(calls=len(data['calls']), peak_upper_bytes=upper,
                recorded_charged_ns=nanoseconds, decimal_upper_charged_ns=rounded_upper)


def correction():
    folder = ROOT / 'algorithms/low_memory_correction_20261212'
    rejected = compressed_json(folder / 'rejected.json.gz.b64')
    trial = compressed_json(folder / 'trial.json.gz.b64')
    audit = compressed_json(folder / 'audit.json.gz.b64')
    a, b, c = map(costs, (rejected, trial, audit))
    assert (a['calls'], b['calls'], c['calls']) == (3, 216, 121)
    assert trial['interruption'] == 'intentional interruption after 3 verified checkpoints\n'
    logs = {x['label']: x['log'] for x in trial['calls']}
    for i in range(3):
        assert logs['verify' + str(i)] == logs['restart' + str(i)]
    total_rank = 0
    equations = 0
    action_entries = 0
    chart_entries = 0
    determinant = 1
    for i in range(50):
        plan = json.loads(logs['plan' + str(i)])
        verified = json.loads(logs['verify' + str(i)])
        total_rank += plan['rank']
        equations += plan['coordinates']
        action_entries += plan['rank'] * plan['incident']
        chart_entries += verified['rank'] * verified['columns']
        determinant = determinant * int(re.search(r'determinant (\d+)', logs['reduce' + str(i)])[1]) % 1000033
    assert (total_rank, equations, determinant) == (50147, 100307, 926115)
    assert (action_entries, chart_entries) == (643186292, 988116718)
    full = [json.loads(x['log']) for x in audit['calls'] if re.fullmatch(r'audit\d+', x['label'])]
    assert len(full) == 50
    assert sum(x['matrices'] for x in full) == 378
    assert sum(x['entries'] for x in full) == 1739328032
    assert all(x['zero_residuals'] == 3 * x['coordinates'] for x in full)
    assert sum(x['zero_residuals'] for x in full) == 300921
    original = read(folder / 'summary.json')
    total = sum(x['recorded_charged_ns'] for x in (a, b, c)) + 240000000000
    conservative = sum(x['decimal_upper_charged_ns'] for x in (a, b, c)) + 240000000000
    peak = max(b['peak_upper_bytes'], c['peak_upper_bytes'])
    assert peak == 713457664 and total == 2877845222911
    assert 10 * peak <= original['historical']['rss_lower_bytes']
    assert conservative <= Decimal(original['historical']['cpu']) * 1000000000
    return dict(variables=77639, rank=total_rank, free_coefficients=77639-total_rank,
                selected_equations=total_rank, redundant_equations=equations-total_rank,
                normalized_chart_entries=chart_entries, native_minor_mod_1000033=determinant,
                complete_original_matrices=378, complete_original_coefficients=1739328032,
                recorded_zero_residuals=300921, raw_invocations=340,
                peak_upper_bytes=peak, recorded_total_cpu_ns=total,
                decimal_upper_total_cpu_ns=conservative,
                reference_peak_lower_bytes=original['historical']['rss_lower_bytes'],
                historical_reference_cpu_seconds=original['historical']['cpu'],
                historical_cross_machine_comparison=True)


def orthogonal():
    folder = ROOT / 'algorithms/quick_orthogonal_20261212/evidence'
    packet = read(folder / 'certificate.json')
    first = list(map(Fraction, packet['first_trace']))
    columns = packet['frame']['columns']
    sums = [Fraction(0)] * (len(columns) + 1)
    count = 0
    for line in (folder / 'orbits.txt').read_text().splitlines():
        _, value, *weights = line.split()
        count += 1
        for weight in weights:
            index, coefficient = map(int, weight.split(':'))
            sums[index] += Fraction(value) * coefficient
    assert count == 1841 == packet['frame']['counts'][2]
    assert sums[:-1] == [first[i] for i in columns]
    raw = -sums[-1] / packet['frame']['multiple']
    rows = [[Fraction(v) for v in r['ordered']] for r in packet['rows']]
    scores = [Fraction(r['second_score']) for r in packet['rows']]
    coefficients = (Fraction(135), Fraction(-90), Fraction(-90))
    selected = (1, 9, 18)
    assert all(first[j] == sum(coefficients[k] * rows[selected[k]][j] for k in range(3))
               for j in range(len(first)))
    correction = sum(coefficients[k] * scores[selected[k]] for k in range(3))
    assert raw == Fraction(packet['raw_third']) == -17280
    assert correction == Fraction(packet['finite_third']) == 25920
    assert raw + correction == Fraction(packet['third_coordinate']) == 8640
    return dict(orbit_rows=count, complete_first_entries=len(first),
                raw_third=str(raw), finite_third=str(correction), third_differential=str(raw+correction))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = dict(schema='independent-historical-performance-review-v1',
                  evidence_commit='ee4585bc41bc4fd8e2e06567b2e6139b019ab47a',
                  panel=panel(), correction=correction(), orthogonal=orthogonal(),
                  solver_executed=False, projection_construction_executed=False,
                  new_timing_experiment=False, new_score_points_awarded=0,
                  limitation='The recorded implementations use projections. No projection-free performance ratio is measured by these archived trials or by this audit.')
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    main()
