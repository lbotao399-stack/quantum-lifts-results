"""Strict-sandbox entry for the existing known Sp3 quantum control only."""
from quantum_controls import run as known_control, SCOPE


def run(task, workdir):
    assert task['control_only'] is True and task['group'] == 'Sp' and task['rank'] == 3
    assert task['control_name'] == 'existing-sp3-two-slice-quantum'
    assert task['blocks'] == SCOPE['blocks']
    receipt = known_control(workdir)
    assert receipt['passed'] and receipt['complete_direct_matrix_check']
    assert receipt['complete_block_certificate_check']
    assert receipt['literal_candidate_with_nonzero_exact_part_checked']
    assert receipt['source_snapshot_unchanged']
    assert receipt['generic_runtime_dependency']['task_time_compilation'] is False
    return {'scientific_status': 'complete', 'decisive_check_passed': True,
            'outcome': 'known_sp3_quantum_control', 'scientific_points_awarded': 0,
            'new_rank_or_target_computation': False, 'control_receipt': receipt}
