#!/usr/bin/env python3
"""Cheap regression checks for the archived decoder and source-pin repairs."""
import json
from pathlib import Path
import sys

import relations
from extend_image_rank import validate_resume_sources


def run(output):
    word = (((0, 0, (0,)), (0, 0, (1,))),)
    expected = [{word: -13}]
    assert relations.decode_exported_rows(relations.native.export_rows(expected)) == expected
    state = {'original_source_pins': relations.pins()}
    validate_resume_sources(state)
    corrupted = {'original_source_pins': dict(state['original_source_pins'])}
    key = 'algorithms/native_solver_20261204/sp3_verify.py'
    corrupted['original_source_pins'][key] = '0' * 64
    rejected = False
    try:
        validate_resume_sources(corrupted)
    except AssertionError:
        rejected = True
    assert rejected
    report = {'passed': True, 'coefficient_first_native_export_round_trip': True,
        'unchanged_dependencies_accepted': True, 'corrupted_native_Q0_dependency_rejected': True,
        'physics_rerun': False, 'cohomology_claim': False,
        'source_sha256': {str(p.relative_to(relations.ROOT)): relations.sha(p)
                         for p in (Path(__file__), relations.HERE / 'relations.py',
                                   relations.HERE / 'extend_image_rank.py')},
        'historical_versions': 'source_snapshots/executed_versions.json',
        'migration_policy': 'Old serialized checkpoints retain their executed hashes. compact_identities.py reconstructs and verifies every scientific polynomial/image hash before emitting a current-version checkpoint. Old source pins are never silently overwritten during a resume.'}
    relations.write_json(output, report)
    print(json.dumps(report, sort_keys=True))


if __name__ == '__main__':
    run(Path(sys.argv[1]))
