#!/usr/bin/env python3
"""Public-inventory eligibility audit; no new Sp4 cohomology is computed."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/physics_rule_20261204'))
from inventory_review import load_authenticated, digest


def main(report):
    ledger = ROOT / 'research-roadmap/claim-ledger'
    archive = json.loads((ledger / 'ARTIFACTS.json').read_text())
    names = ['claims.json', 'advertised-native-inputs.json',
             'inventory/manifest.json', 'inventory/public_sources.json.gz']
    claims, native, inventory, sources = [load_authenticated(name, archive) for name in names]
    targets = {(7, 0, 0, 3, 3), (3, 3, 7, 0, 0)}
    indexed, weights = [], 0

    def walk(value, address=''):
        nonlocal weights
        if isinstance(value, dict):
            weight = value.get('native_weight')
            if isinstance(weight, list) and len(weight) == 5:
                weights += 1
                if all(isinstance(x, int) for x in weight) and tuple(weight) in targets:
                    indexed.append(address)
            for key, item in value.items():
                walk(item, address + '/' + key)
        elif isinstance(value, list):
            for i, item in enumerate(value):
                walk(item, address + '/' + str(i))

    walk(native)
    assert not indexed
    distinct = {row['sha256']: row for row in sources.values()}
    patterns = [re.compile(r'(?<!\d)' + r'\s*[,;]\s*'.join(map(str, weight)) + r'(?!\d)')
                for weight in targets]
    literal = []
    for row in distinct.values():
        assert not any(x in row.get('path', row['id']).lower() for x in ('highly_innovative', '/private/'))
        assert digest(row['text'].encode()) == row['sha256']
        if any(pattern.search(row['text']) for pattern in patterns):
            literal.append(row['id'])
    assert not literal
    report_data = Path(report).read_bytes()
    assert hashlib.sha1(b'blob ' + str(len(report_data)).encode() + b'\0' + report_data).hexdigest() == '7a6f2e1d5c21831db92f089dae2870a200f1852c'
    census = list(csv.DictReader((ROOT / 'data/N4_SO_Sp_levels.csv').open()))
    sp4 = [row for row in census if row['group'] == 'Sp4']
    assert max(int(row['j']) for row in sp4) == 28
    assert all(row['f'] == '0' and not row['hits'] for row in sp4)
    partial = next(row for row in sp4 if row['j'] == '28')
    assert partial['sectors_done'] == '12' and partial['sectors_total'] == '116' and partial['h_computed'] == '442'
    by_id = {row['id']: row for row in claims['claims']}
    descriptions = [
        ('historical-class-sp2-threshold', 'Only rank2, weight(3,2,2;1,1), length7 is claimed. No uniform rank parameter or rank4 member is supplied.'),
        ('historical-class-sp3-threshold', 'Only rank3, weight(5,2,2;1,1), length9 is claimed. The supplement proves its relationship to the fixed rank3 omega, not a Sp(N) threshold formula.'),
        ('historical-class-sp3-omega', 'Fixed rank3 omega at(5,0,0;3,3), length9 is a known family. It is not the requested rank4 native block.'),
        ('sp-rank-window', 'The complete unbounded-rank theorem fixes weight(5,0,0;3,3), length9, and proves vanishing atN>=4. It neither supplies nor excludes the different weight(7,0,0;3,3), length11.'),
        ('public-algorithms-dual-singlets-20261118-sp3-omega-readme-md', 'All-order survival and the four-substitution return72 are established only for fixed Sp3omega. The lowered weight(7,2,2;1,1) does appear elsewhere as a Sp3 incoming source; this is a different gauge group, not evidence for a Sp4 family.'),
    ]
    semantics = [{'claim_id': identifier, 'group': by_id[identifier]['group'],
                  'decision': description, 'immutable_references': by_id[identifier]['certificate']}
                 for identifier, description in descriptions]
    result = {
        'status': 'eligible_prospective_search_not_a_positive_scientific_gate',
        'points_awarded': 0,
        'candidate': {'group': 'Sp(4)=USp(8)', 'native_spacetime_first_weight': [3, 3, 7, 0, 0],
                      'native_flavour_first_weight': [7, 0, 0, 3, 3], 'length': 11, 'level': 32},
        'quantum_or_classical_target_computations_in_this_audit': 0,
        'frozen_inventory_baseline': inventory['baseline'],
        'indexed_finite_native_inputs': len(native['records']),
        'recursive_native_weight_occurrences': weights,
        'distinct_public_texts': len(distinct),
        'indexed_target_tuple_matches': indexed, 'literal_target_tuple_matches': literal,
        'semantic_decisions': semantics,
        'linked_report': {
            'repository': 'davidsd/fortuity-ai', 'commit': '4256f207986029540060fb44dd494746828f65ce',
            'path': 'summary/fortuity-summary.tex', 'git_blob': '7a6f2e1d5c21831db92f089dae2870a200f1852c',
            'sha256': digest(report_data),
            'decision': 'Inspected sections6.1-6.7 and the global scope. The proved rank-dependent brane-fusion construction is orthogonal. The report has no Sp(N):(2N-1,2,2;1,1) construction and no requested Sp4j32 answer.'},
        'partial_census': {'source': 'data/N4_SO_Sp_levels.csv',
                           'sha256': digest((ROOT / 'data/N4_SO_Sp_levels.csv').read_bytes()),
                           'Sp4_j28': partial,
                           'limit': 'The lower partner(7,2,2;1,1), length11 lies atj28. The aggregate partial census is not a per-charge manifest and does not prove that lower block uncomputed. Its fortuitous count is0, so it supplies no accepted positive rank4 seed. The actual proposedj32 block is beyond the table.'},
        'family_equivalence_rule': 'The two known rank2/rank3 points alone are not a proved uniform construction. A future positive result must still be proved nonzero modulo the complete joint span of products, descendants and all previously accepted families. A proved rank/parameter identification with an old construction would disqualify a new-family point; no domain split can increase the count.',
        'remaining_scientific_requirements': ['Candidate-free complete registered search and all Pro-budget logs if claiming F-B06.',
            'Exact finite closure, non-exactness, fortuity and full proper-product/descendant independence.',
            'First nonzero quantum differential, or exhaustive all-order incoming and outgoing exclusion with all homogeneous corrections.',
            'Independent decisive review of the complete result; this inventory receipt alone accepts neither F-C04 nor F-B06.'],
        'novelty_limit': 'Relative to the frozen public project inventory and participant provenance. No external-literature priority claim and no assertion about quarantined or other private work.',
        'input_sha256': {name: digest((ledger / name).read_bytes()) for name in names},
        'script_sha256': digest(Path(__file__).read_bytes()),
    }
    destination = HERE / 'sp4-pretrial-inventory.json'
    destination.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'indexed_finite_native_inputs',
        'distinct_public_texts', 'indexed_target_tuple_matches', 'literal_target_tuple_matches')}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--linked-report', type=Path, required=True)
    args = parser.parse_args()
    main(args.linked_report)
