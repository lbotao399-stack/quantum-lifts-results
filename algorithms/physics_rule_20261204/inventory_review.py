#!/usr/bin/env python3
"""Authenticate and check the frozen public inventory for scalar trial 2.

This is an evidence audit, not an independent target computation.  It reads
no target multiplicities and imports no prediction or native counting code.
The semantic exclusions recorded below are the reviewer's inspected scope
decisions; the tuple/text checks do not replace those decisions.
"""
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LEDGER = ROOT / 'research-roadmap/claim-ledger'
TRIAL_COMMIT = '56c311f429143cf76844b077e6c97c066af1b0ee'
BASELINE = 'ae0b6e5dad68d84df171d93af43ca415e302dba2'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load_authenticated(name, manifest):
    specification = next(row for row in manifest['files'] if row['path'] == name)
    data = (LEDGER / name).read_bytes()
    assert len(data) == specification['bytes']
    assert digest(data) == specification['sha256']
    return json.loads(gzip.decompress(data) if name.endswith('.gz') else data)


def main():
    archive = json.loads((LEDGER / 'ARTIFACTS.json').read_text())
    names = ['claims.json', 'advertised-native-inputs.json',
             'inventory/manifest.json', 'inventory/public_sources.json.gz']
    claims, native, inventory, sources = [load_authenticated(name, archive) for name in names]
    registration_path = 'algorithms/physics_rule_20261204/registration-trial2.json'
    registration_bytes = subprocess.check_output(
        ['git', 'show', TRIAL_COMMIT + ':' + registration_path], cwd=ROOT)
    assert registration_bytes == (ROOT / registration_path).read_bytes()
    registration = json.loads(registration_bytes)
    sectors = registration['held_out_sectors']
    assert len(sectors) == 12
    assert {(row['group'], row['theta'][0]) for row in sectors} == {
        (f'SU({N})', m) for N in [4, 5, 6] for m in [20, 21, 22, 23]}
    targets = {(m, m, m, 0, 0) for m in [20, 21, 22, 23]}
    indexed_matches = []
    scanned_weight_occurrences = 0

    def walk(value, address=''):
        nonlocal scanned_weight_occurrences
        if isinstance(value, dict):
            weight = value.get('native_weight')
            if isinstance(weight, list) and len(weight) == 5:
                scanned_weight_occurrences += 1
                if all(isinstance(x, int) for x in weight) and tuple(weight) in targets:
                    indexed_matches.append(address)
            for key, child in value.items():
                walk(child, address + '/' + key)
        elif isinstance(value, list):
            for i, child in enumerate(value):
                walk(child, address + '/' + str(i))

    walk(native)
    assert not indexed_matches
    distinct_sources = {row['sha256']: row for row in sources.values()}
    patterns = {m: re.compile(r'(?<!\d)' + str(m) + r'\s*[,;]\s*' + str(m)
                             + r'\s*[,;]\s*' + str(m) + r'(?!\d)')
                for m in [20, 21, 22, 23]}
    literal_matches = []
    for row in distinct_sources.values():
        assert not any(x in row.get('path', row['id']).lower() for x in ['highly_innovative', '/private/'])
        assert digest(row['text'].encode()) == row['sha256']
        for m, pattern in patterns.items():
            if pattern.search(row['text']):
                literal_matches.append({'source': row['id'], 'equal_flavour_degree': m})
    assert not literal_matches
    by_id = {row['id']: row for row in claims['claims']}
    semantics = [
        ('historical-frontier-su4', 'Complete full-jet census ends at j=28; the separately recorded BMN census reaches j=30. Neither contains j=120,126,132,138.'),
        ('historical-frontier-su5', 'Complete census ends at j=28 with partial j=29,30; the new four levels lie outside all these windows.'),
        ('historical-frontier-su6', 'Complete census ends at j=30 with a partial j=31; the new four levels lie outside all these windows.'),
        ('public-status-md', 'The historical unfinished SU4 calculations concern j=28,29,30; no high-charge target answer is supplied.'),
        ('np-index-n4-scalar-detector', 'The native scalar quotient, scheme-level Cartan identification and protection are old inputs. This theorem does not evaluate the complete rectangular SU3-singlet multiplicities or their first odd thresholds.'),
        ('np-index-n4-total-descendants', 'Counts one-complex-scalar half-BPS primaries and their total translations. These are not the complete three-flavour rectangular singlet spaces. Translations do not identify the twelve n_plus=n_minus=0 scalar sectors.'),
        ('public-algorithms-dual-singlets-20261118-unitary-readme-md', 'Its quantified family has Y=theta1. The registered scalar family has Y=3m and theta1=m with m>=1, so none of the twelve sectors belongs to that old family.'),
        ('public-notes-gram-determinants-commuting-schemes-tex', 'The Gram theorem treats total degree 2d and shape (2 repeated d times); its pure three-flavour scalar component is m=2. It does not give the general rectangular multiplicity series at m>=20.'),
        ('public-readme-md', 'The SU4 BMN census through30 invalidates the m=5 case in trial1. It supplies no full scalar answer at the four new levels.'),
        ('public-supplement-supplement-tex', 'The general census algorithm is reusable input, not precomputed target data. Its finite tables and linked canonical census records do not reach the new levels for SU4/5/6.'),
    ]
    decisions = []
    for identifier, decision in semantics:
        row = by_id[identifier]
        decisions.append({'claim_id': identifier, 'group': row['group'],
                          'reviewed_scope': row['scope'], 'decision': decision,
                          'immutable_references': row['certificate']})
    result = {
        'passed_inventory_exclusion_review': True,
        'score_awarded_by_this_receipt': 0,
        'frozen_scientific_baseline_commit': BASELINE,
        'trial2_registration_commit': TRIAL_COMMIT,
        'trial2_registration_sha256': digest(registration_bytes),
        'inventory_baseline_commit': inventory['baseline'],
        'frozen_inventory_document_occurrences': inventory['document_count'],
        'distinct_archived_public_contents_reviewed_for_literal_target_tuples': len(distinct_sources),
        'canonical_semantic_claims': len(claims['claims']),
        'indexed_finite_native_inputs': len(native['records']),
        'indexed_quantified_domains': len(native['quantified_charge_domains']),
        'all_recursive_native_weight_occurrences_checked': scanned_weight_occurrences,
        'exact_target_tuple_matches_including_adjacent_and_correction_slots': indexed_matches,
        'literal_target_triple_matches': literal_matches,
        'semantic_scope_exclusions': decisions,
        'trial1_status': 'Retained: all12 exact results agree, but D04 credit is zero because SU4 m=5 and SU6 m=5 were inside historical computed census windows.',
        'prospective_boundary': 'Rule calculations are forecasts. The independent native monomial-orbit target calculation for these12 sectors is permitted only after the recorded trial2 registration; this audit performs no such target calculation.',
        'equivalence_review': 'Gauge-algebra ranks3,4,5 differ. Within a rank the four total scalar degrees60,63,66,69 and physical levels120,126,132,138 differ; field relabeling preserves them and total translations add dotted degree. No established symmetry/descendant identification transports one complete scalar multiplicity to another.',
        'novelty_limit': 'New relative to the frozen public project inventory and declared participant provenance. No external-literature priority claim and no assertion about private calculations elsewhere.',
        'input_sha256': {name: digest((LEDGER / name).read_bytes()) for name in names},
        'script_sha256': digest(Path(__file__).read_bytes()),
    }
    (HERE / 'inventory-review.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in [
        'passed_inventory_exclusion_review', 'indexed_finite_native_inputs',
        'distinct_archived_public_contents_reviewed_for_literal_target_tuples',
        'exact_target_tuple_matches_including_adjacent_and_correction_slots',
        'literal_target_triple_matches']}))


if __name__ == '__main__':
    main()
