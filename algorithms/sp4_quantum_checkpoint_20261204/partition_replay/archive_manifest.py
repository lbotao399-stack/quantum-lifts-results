#!/usr/bin/env python3
"""Archive the completed independent replay and its complete rational basis."""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    replay_path = PACKET / 'independent-extended-partitioned.json'
    basis_path = PACKET / 'identity-basis-311.json.gz'
    replay = json.loads(replay_path.read_text())
    basis = json.loads(gzip.decompress(basis_path.read_bytes()))
    assert replay['passed'] and replay['certified_rank_lower_bound'] == 195
    assert basis['passed'] and basis['dimension'] == 311 and basis['codimension'] == 0
    assert basis['complete'] is True and basis['complete_identity_space_dimension'] == 311
    assert basis['combined_certificate']['independent_sha256'] == sha(replay_path)
    assert replay['pins']['partition_plan_sha256'] == sha(PACKET / replay['partition_plan_relativepath'])
    paths = [PACKET / 'I10_AND_METHOD_MANIFEST.json', replay_path, basis_path]
    paths += sorted(p for p in HERE.rglob('*') if p.is_file() and p.suffix in ('.py', '.json', '.md', '.txt'))
    assert len(paths) == len(set(paths))
    receipts = []
    for path in sorted(HERE.rglob('partition-*-stage-*.json')):
        record = json.loads(path.read_text())
        assert record['schema'] == 'sp4-native-replay-worker-process-receipt-v1'
        assert record['partition_plan_sha256'] == sha(path.parent / 'PLAN.json')
        assert record['transcript_sha256'] == sha(path.parent / record['combined_stdout_stderr'])
        assert record['worker_sha256'] == sha(path.parent / 'worker.py')
        assert record['launcher_sha256'] == sha(path.parent / 'run_stage.py')
        receipts.append({'file': str(path.relative_to(PACKET)), **record})
    assert {r['partition'] for r in receipts} == {0, 1}
    output = {
        'schema': 'sp4-complete-independent-replay-archive-manifest-v1',
        'date': '2026-12-04', 'passed': True,
        'certified_combined_rank_lower_bound': 195,
        'determinant_mod_1000003': 919103,
        'native_source_coefficients_reconstructed': replay['full_native_source_coordinates'],
        'native_image_coefficients_reconstructed': replay['full_native_image_coordinates'],
        'functional_values_compared': replay['total_values_compared'],
        'rational_identity_basis': {'dimension': 311, 'ambient_dimension': 311,
                                   'codimension': 0, 'complete': True,
                                   'boundary_subspace_dimension': 116,
                                   'combined_map_rank': 195},
        'original_construction_goal': 196, 'original_construction_goal_achieved': False,
        'complete_identity_basis_in_this_manifest': True,
        'incoming_and_outgoing_theorem_assembled_separately': True,
        'source_packet_manifest_sha256': sha(PACKET / 'I10_AND_METHOD_MANIFEST.json'),
        'files': [{'path': str(p.relative_to(PACKET)), 'bytes': p.stat().st_size, 'sha256': sha(p)} for p in paths],
        'native_replay_resources': replay['resources'],
        'worker_process_execution_receipts': receipts,
        'resource_scope': 'Native stage CPU and process CPU are different accounting scopes and are not added together. Process receipts include imports. The normalized prefix retains its own stage CPU only. Overlapping worker wall times are not summed. Prior production and interrupted slow attempts remain in the earlier method manifest.',
        'mathematical_scope': 'The complete native reconstruction certifies the nonzero 195-minor. The separately audited boundary116 packet and direct character dimension311 then give a complete 311-vector rational identity basis. The root exact-sequence and outgoing certificates compose the finite-source vanishing and conditional formal-survival theorem separately. No new score is claimed by this archive.'}
    target = PACKET / 'INDEPENDENT_REPLAY_MANIFEST.json'
    target.write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps({'passed': True, 'files': len(paths), 'manifest_sha256': sha(target),
                      'worker_processes_recorded': len(receipts)}))


if __name__ == '__main__':
    main()
