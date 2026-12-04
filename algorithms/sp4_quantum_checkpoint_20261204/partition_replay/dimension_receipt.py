#!/usr/bin/env python3
"""Independent literal-character count of the complete length-twelve identity deficit."""
from collections import Counter
import hashlib
from itertools import permutations
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'algorithms/sp4_incoming_20261204'))
from verify_characters import inventory, characters


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (120, 130))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    plan = json.loads((HERE / 'DIMENSION_PLAN.json').read_text())
    for filename, digest in plan['source_sha256'].items():
        assert sha(ROOT / filename) == digest, filename
    old_path = ROOT / 'algorithms/sp4_incoming_20261204/receipts/independent-characters.json'
    old = json.loads(old_path.read_text())
    assert old['passed'] is True
    for filename, digest in old['source_sha256'].items():
        assert sha(ROOT / filename) == digest, filename
    old_values = next(row for row in old['records'] if row['length'] == 12)
    records = []
    for rank in (4, 12):
        values, calls = Counter(), Counter()
        for perm in permutations(range(3)):
            weight = tuple((8, 3, 3)[i] + perm[i] - i for i in range(3))
            sign = (-1) ** sum(a > b for i, a in enumerate(perm) for b in perm[i + 1:])
            for bosons, fermions in inventory(weight, 12):
                multiplicity = characters.gauge_multiplicity(bosons, fermions, rank)
                values[sum(fermions)] += sign * multiplicity
                calls[sum(fermions)] += 1
        assert all(value >= 0 for value in values.values())
        record = {'symplectic_rank': rank, 'native_length': 12,
                  'flavour_first_weight': [8, 3, 3, 0, 0],
                  'fermion_dimensions': {str(k): v for k, v in sorted(values.items()) if v},
                  'total': sum(values.values()),
                  'weyl_inventory_terms': {str(k): v for k, v in sorted(calls.items())}}
        records.append(record)
    assert records[0]['fermion_dimensions'] == old_values['fermion_dimensions']
    assert records[0]['total'] == old_values['total'] == 9155
    assert records[1]['total'] == 9466
    differences = {degree: records[1]['fermion_dimensions'].get(degree, 0)
                   - records[0]['fermion_dimensions'].get(degree, 0)
                   for degree in sorted(set(records[0]['fermion_dimensions']) | set(records[1]['fermion_dimensions']))}
    assert all(value >= 0 for value in differences.values())
    assert sum(differences.values()) == 311
    result = {'schema': 'independent-Sp4-stable-minus-finite-identity-dimension-v1',
              'passed': True, 'plan_sha256': sha(HERE / 'DIMENSION_PLAN.json'),
              'source_sha256': plan['source_sha256'],
              'inherited_finite_character_receipt_sha256': sha(old_path),
              'method': 'Independent seven-letter occupation inventory, GL3 Weyl alternation, and literal rim-strip symplectic characters; no matrix or identity-rank sampling.',
              'records': records, 'identity_dimensions_by_fermion_degree': differences,
              'universal_dimension': 9466, 'finite_dimension': 9155, 'identity_dimension': 311,
              'stable_rank_justification': 'An adjoint letter is Sym^2 of the defining symplectic representation. Twelve letters use24 defining indices. At symplectic rank12 the first Pfaffian tensor relation needs26 indices, so there are no additional finite-rank relations. Slot symmetrization and the GL3 highest-weight projector preserve this stable identification over Q.',
              'identity_dimension_basis': 'The defining symplectic contraction theorem spans every finite invariant. In characteristic zero taking these finite-dimensional highest-weight spaces is exact; the kernel dimension is therefore the stable character dimension minus the finite character dimension.',
              'score_points': 0,
              'resources': {'CPU_ns': time.process_time_ns() - cpu,
                            'wall_ns': time.monotonic_ns() - wall,
                            'peak_RSS_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}}
    out = HERE / 'dimension-receipt.json'
    out.write_text(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps({'passed': True, 'records': records, 'identity_dimension': 311,
                      'resources': result['resources']}), flush=True)


if __name__ == '__main__':
    main()
