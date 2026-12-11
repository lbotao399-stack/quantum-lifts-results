"""Whole saved-prefix overlap and exact sums, with no producer imports."""
from fractions import Fraction
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[2]


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data)), sha256(data).hexdigest()


def encoded(parent):
    return json.dumps(parent, separators=(',', ':'))


def run(args):
    assert not args.out.exists()
    cpu = time.process_time_ns()
    source_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    candidate, candidate_hash = load(args.candidate)
    reference, reference_hash = load(args.reference)
    inventory, inventory_hash = load(args.inventory)
    assert inventory['status'] == 'complete_independent_structural_inventory'
    segment = candidate['continuations'][-1]
    start, end = segment['starting_completed_orbits'], segment['completed_orbits']
    assert start == 14500 and end == 14600
    assert candidate['completed_quantum_action_orbits'] == end
    assert reference['completed_quantum_action_orbits'] >= end
    assert candidate['source_parameters'] == reference['source_parameters'] == inventory['source_parameters']
    assert candidate['coordinates'] == reference['coordinates'] == inventory['coordinates']
    assert len(candidate['coordinates']) == 152
    assert segment['independent_inventory_sha256'] == inventory_hash
    assert candidate['complete_parent_transform_sha256'] == inventory['coverage']['complete_parent_transform_sha256']
    assert segment['saved_prefix_quantum_action_recomputed'] is False
    assert segment['saved_prefix_source_coefficients_recomputed'] is False
    checkpoint_path = ROOT / segment['checkpoint_path']
    checkpoint, checkpoint_hash = load(checkpoint_path)
    assert checkpoint_hash == segment['checkpoint_sha256']
    assert checkpoint['completed_quantum_action_orbits'] == start
    positions = {encoded(parent): index for index, (parent, _) in enumerate(inventory['groups'])}
    assert len(positions) == len(inventory['groups']) == 109393
    expected = [row for row in reference['contraction_rows'] if positions[encoded(row['parent'])] < end]
    before = [row for row in expected if positions[encoded(row['parent'])] < start]
    assert before == checkpoint['contraction_rows']
    actual = candidate['contraction_rows']
    differences = []
    if len(actual) != len(expected):
        differences.append({'kind': 'retained_row_count', 'actual': len(actual), 'expected': len(expected)})
    for index in range(max(len(actual), len(expected))):
        a = actual[index] if index < len(actual) else None
        b = expected[index] if index < len(expected) else None
        if a != b:
            differences.append({'kind': 'complete_retained_row', 'row': index, 'actual': a, 'expected': b})
    sums = dict.fromkeys(candidate['coordinates'], Fraction())
    nonzero = 0
    for row in expected:
        coefficient = Fraction(row['source_coefficient'])
        if coefficient:
            nonzero += 1
        weights = dict(row['weights'])
        assert len(weights) == len(row['weights']) and set(weights) <= set(sums)
        for index, value in weights.items():
            sums[index] += coefficient * Fraction(value)
    for index, actual_value in zip(candidate['coordinates'], candidate['values']):
        if Fraction(actual_value) != sums[index]:
            differences.append({'kind': 'accumulated_coordinate', 'coordinate': index,
                                'actual': actual_value, 'expected': str(sums[index])})
    assert nonzero == candidate['nonzero_source_orbits']
    assert source_hash == sha256(Path(__file__).read_bytes()).hexdigest()
    for path, expected_hash in ((args.candidate, candidate_hash), (args.reference, reference_hash),
                                (args.inventory, inventory_hash), (checkpoint_path, checkpoint_hash)):
        assert sha256(path.read_bytes()).hexdigest() == expected_hash
    result = {'passed': not differences, 'status': 'passed_complete_saved_prefix_overlap' if not differences else 'failed_overlap',
              'source_sha256': source_hash, 'candidate_path': str(args.candidate.relative_to(ROOT)),
              'candidate_sha256': candidate_hash, 'reference_path': str(args.reference.relative_to(ROOT)),
              'reference_sha256': reference_hash, 'inventory_sha256': inventory_hash,
              'starting_completed_orbits': start, 'completed_orbits': end,
              'complete_retained_rows_compared': len(expected),
              'new_retained_rows_compared': len(expected) - len(before),
              'zero_action_orbits_in_overlap': end - start - (len(expected) - len(before)),
              'complete_accumulated_coordinates_compared': len(sums), 'differences': differences,
              'processor_nanoseconds': time.process_time_ns() - cpu,
              'scope': 'Every retained source/action row through orbit14600 and every accumulated coordinate agree with the authenticated original continuation. Absence of zero-action rows is checked by complete orbit positions. This is a 100-orbit overlap, not a full first-image or a separate native Q1 replay.'}
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'complete_retained_rows_compared',
                                                  'new_retained_rows_compared', 'zero_action_orbits_in_overlap')}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('candidate', 'reference', 'inventory', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    for name in ('candidate', 'reference', 'inventory', 'out'):
        setattr(args, name, getattr(args, name).resolve())
    run(args)
