"""Independent read-only authentication of the generic runtime-v8 controls.

No runtime controller, worker, discovery task, or native mathematical kernel
is launched. The verifier does not import the production dependency helper.
"""
from collections import Counter
import csv
from hashlib import sha256
from importlib import metadata, util
import io
import gzip
import json
from math import ceil
from pathlib import Path
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
CODE = ROOT / 'algorithms/pro_discovery_streamed_20261211'
CONTROL = CODE / 'controls/runtime-v8'
PACKAGES = {'numpy': 'numpy', 'scipy': 'scipy', 'flint': 'python-flint',
            'psutil': 'psutil', 'charset_normalizer': 'charset-normalizer',
            '_distutils_hack': 'setuptools'}


def require(value, reason):
    if not value:
        raise AssertionError(reason)


def digest(path):
    result = sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def retained_path(original, workspace):
    return CONTROL / 'workspace' / Path(original).relative_to(workspace)


def verify():
    began, cpu = time.monotonic_ns(), time.process_time_ns()
    review_path = CONTROL / 'review.json'
    manifest_path = CONTROL / 'SOURCE_MANIFEST.json'
    state_path = CONTROL / 'workspace/TRIAL.json'
    review, manifest, state = map(load, (review_path, manifest_path, state_path))
    require(review['passed'] is True and review['task_selected'] is False
            and review['score_claim'] == 0, 'The generic controls have an incorrect scope')
    require(digest(manifest_path) == review['source_manifest_sha256']
            and digest(state_path) == review['runtime_state_sha256'],
            'A recorded control manifest or final state changed')
    require(manifest['sources'] == review['source_pins'], 'The frozen source maps differ')
    snapshots, current_match = {}, {}
    for name, expected in review['source_pins'].items():
        snapshot = CONTROL / Path(name).name
        require(digest(snapshot) == expected, 'A retained source snapshot differs from its control pin')
        snapshots[name] = expected
        current_match[name] = digest(ROOT / name) == expected
    snapshots['runtime_controls.py'] = digest(CONTROL / 'runtime_controls.py')
    current_match['runtime_controls.py'] = digest(CODE / 'runtime_controls.py') == snapshots['runtime_controls.py']

    installed = manifest['installed_dependencies']
    require(installed == state['installed_dependencies'], 'The stage envelope changed its dependency freeze')
    require({key: value['distribution'] for key, value in installed['packages'].items()} == PACKAGES,
            'The generic dependency package set differs')
    all_files, roots, package_counts = set(), set(), {}
    for module, distribution in PACKAGES.items():
        current = metadata.distribution(distribution)
        root = Path(current.locate_file('')).resolve()
        roots.add(str(root))
        declared = installed['packages'][module]
        require(current.version == declared['version'], 'A dependency version differs')
        require(str(Path(util.find_spec(module).origin).resolve()) == declared['module_origin'],
                'A dependency module origin differs')
        record = current.read_text('RECORD')
        require(record is not None, 'The installed dependency has no distribution RECORD')
        # The runtime is a trimmed installation: RECORD also lists wheel
        # files that are absent. Inventory every installed file, while the
        # frozen RECORD bytes retain the absent names for later detection.
        listed = {Path(current.locate_file(row[0])).resolve()
                  for row in csv.reader(io.StringIO(record)) if row
                  and Path(current.locate_file(row[0])).is_file()}
        trees = {root / path.relative_to(root).parts[0] for path in listed
                 if path.is_relative_to(root)
                 and (root / path.relative_to(root).parts[0]).is_dir()}
        complete = listed | {path.resolve() for tree in trees for path in tree.rglob('*')
                             if path.is_file()}
        complete = {str(path) for path in complete
                    if path.suffix != '.pyc' and '__pycache__' not in path.parts}
        require(complete == set(declared['files']),
                'A complete installed distribution inventory differs: ' + module)
        package_counts[module] = len(complete)
        all_files.update(complete)
    require(roots == set(installed['package_roots']) == set(state['dependency_roots']),
            'The declared mathematical-package roots differ from the actual roots')
    require(all_files == set(installed['files']) and len(all_files) == installed['file_count'] == 2348,
            'The complete dependency-file inventory is incomplete')
    byte_count = 0
    for name in sorted(all_files):
        path = Path(name)
        require(path.is_file() and digest(path) == installed['files'][name],
                'An installed dependency byte stream changed: ' + name)
        byte_count += path.stat().st_size
    require(byte_count == installed['total_file_bytes'] == review['installed_dependency_bytes'] == 195133213,
            'The exact complete dependency-byte count differs')
    executable = Path(sys.executable).resolve()
    require(str(executable) == installed['runtime']['executable']
            and digest(executable) == installed['runtime']['executable_sha256'],
            'This receipt review is not using the recorded interpreter bytes')

    require(sys.version == installed['runtime']['python'], 'The recorded interpreter version differs')
    archive_path = CONTROL / 'ARCHIVE_INTEGRITY.json'
    archive = load(archive_path)
    require(archive['task_selected'] is False and archive['score_claim'] == 0,
            'The archived control has the wrong task scope')
    actual_files = {str(path.relative_to(CONTROL)) for path in CONTROL.rglob('*') if path.is_file()}
    require(actual_files == set(archive['files']) | {'ARCHIVE_INTEGRITY.json'},
            'The complete retained archive inventory differs')
    for name, expected in archive['files'].items():
        require(digest(CONTROL / name) == expected, 'A retained archive file changed: ' + name)
    original_workspace = Path(archive['original_workspace'])
    compressed = {}
    for entry in archive['compressed_artifacts']:
        path = CONTROL / entry['archived_path']
        require(digest(path) == entry['compressed_sha256'] and path.stat().st_size == entry['compressed_bytes'],
                'A compressed retained artifact changed')
        value, count = sha256(), 0
        with gzip.open(path, 'rb') as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                value.update(block)
                count += len(block)
        require(count == entry['uncompressed_bytes'] and value.hexdigest() == entry['uncompressed_sha256'],
                'The full uncompressed retained artifact differs')
        compressed[entry['original_path']] = (count, value.hexdigest())

    limits = state['limits']
    require(state['status'] == 'finished' and state['resource_compliant'] is True,
            'The generic v8 resource envelope did not finalize successfully')
    require(limits['controller_memory_bytes'] + limits['worker_memory_bytes']
            + limits['tmpfs_file_data_memory_reservation_bytes'] == limits['aggregate_memory_bytes'] == 2**34,
            'The complete process and tmpfs memory reservations do not add up')
    require(state['filesystem_envelope']['filesystem_type'] == 'tmpfs'
            and state['filesystem_envelope']['capacity_bytes'] == limits['tmpfs_file_data_memory_reservation_bytes']
            <= limits['disk_bytes'] == 10 * 2**30,
            'The kernel file-data reservation is not within the full disk envelope')
    require(state['filesystem_envelope'] == review['filesystem_envelope'], 'The filesystem receipt differs')
    require(len(state['stages']) == len(review['stages']) == 5
            and len(state['controller_invocations']) == 7, 'The complete generic invocation inventory differs')
    require([entry['status'] for entry in state['stages']] == ['accepted', 'failed', 'cancelled', 'cancelled', 'accepted'],
            'A failed or cancelled control was promoted to acceptance')
    require(state['controller_invocations'] == review['controller_invocations'], 'The invocation review differs')
    expected_charge = state['start_controller']['charged_cpu_seconds_upper_bound']
    prior_artifacts, summaries = {}, []
    stage_by_id = {row['identifier']: row for row in state['stages']}
    stage_summaries = {row['stage']: row for row in review['stages']}
    deadline = state['started_monotonic_ns'] + limits['wall_seconds'] * 10**9
    for invocation in state['controller_invocations']:
        require(invocation['remaining_cpu_seconds_at_entry'] == limits['cpu_seconds'] - expected_charge,
                'A controller invocation started with the wrong permanent CPU liability')
        require(invocation['permanent_wall_deadline_monotonic_ns'] == deadline
                and invocation['wall_alarm_seconds_remaining_at_checkpoint'] > 0,
                'An invocation reset or disabled the permanent wall deadline')
        controller = invocation['controller']
        require(controller['charged_cpu_seconds_upper_bound'] >= ceil(controller['observed_cpu_seconds_at_checkpoint']) + 1
                and controller['final_RLIMIT_CPU_seconds'] < controller['charged_cpu_seconds_upper_bound'],
                'The controller finalization lacks a conservative CPU reserve')
        identifier = invocation.get('stage_identifier')
        if identifier is None:
            if invocation['action'] == 'run:preflight-refusal':
                require(invocation['status'] == 'refused' and invocation['accepted'] is False,
                        'An early refusal was not retained and charged')
            else:
                require(invocation['action'] == 'finish' and invocation['accepted'] is True
                        and controller == state['finish_controller'], 'The final invocation differs')
            expected_charge += controller['charged_cpu_seconds_upper_bound']
            continue
        stage = stage_by_id[identifier]
        audit = CONTROL / 'workspace/stages' / identifier
        require(load(audit / 'run_receipt.json') == stage, 'A stage receipt differs from the permanent state')
        reserved, context = load(audit / 'run_start.json'), load(audit / 'worker_context.json')
        require(reserved['status'] == 'reserved' and reserved['accepted'] is False,
                'A stage was not reserved before worker release')
        for key in ('identifier', 'stage', 'command', 'source_pins', 'write_roots',
                    'worker_wall_seconds', 'worker_RLIMIT_CPU_seconds', 'controller_cpu_reservation',
                    'total_cpu_reservation', 'monotonic_started_ns'):
            require(reserved[key] == stage[key], 'A reserved stage field changed: ' + key)
        require(stage['controller'] == controller and stage['controller_invocation_identifier'] == invocation['identifier'],
                'The stage controller and invocation disagree')
        require(context['source_pins'] == state['source_pins']
                and context['installed_dependencies'] == installed and context['artifact_files'] == prior_artifacts,
                'A worker received the wrong immutable source/artifact context')
        require(context['cpu_seconds_charged_upper_bound'] == expected_charge
                + invocation['controller_cpu_reservation'] + stage['total_cpu_reservation'],
                'The complete worker and controller CPU liability was not reserved before release')
        require(stage['total_cpu_reservation'] == stage['worker_RLIMIT_CPU_seconds'] + 1,
                'The worker hard CPU reservation lacks its rounding allowance')
        require(stage['worker_cpu_seconds_charged_upper_bound'] == ceil(stage['worker_cpu_seconds']),
                'The reaped worker CPU was not conservatively charged')
        require(stage['worker_handshake']['RLIMIT_AS'] == limits['worker_memory_bytes']
                and stage['worker_handshake']['RLIMIT_CPU'] == stage['worker_RLIMIT_CPU_seconds']
                and stage['worker_handshake']['isolation']['enabled'] is True,
                'The live worker limits differ from the reservation')
        require(not stage['violation'] and not stage['policy_blocks'] and stage['source_files_unchanged']
                and stage['prior_artifacts_unchanged'] and stage['installed_dependencies_unchanged'],
                'A generic control has an unresolved provenance or resource violation')
        require(not (audit / 'policy.jsonl').read_bytes(), 'An input-policy block was omitted')
        if stage['status'] == 'accepted':
            require(stage['accepted'] is True and stage['exit_code'] == 0 and stage['cancellation'] is None,
                    'An accepted control is inconsistent')
        elif stage['status'] == 'failed':
            require(stage['accepted'] is False and stage['exit_code'] == 1 and stage['cancellation'] is None,
                    'The prescribed worker failure was not retained')
        else:
            require(stage['accepted'] is False and stage['exit_code'] == -9
                    and stage['cancellation']['origin'] == ('controller-standard-input'
                        if stage['stage'] == 'stdin-cancel' else 'controller-signal'),
                    'A cancellation lacks its measured worker termination')
        environment = context['worker_environment']
        for name in ('TMPDIR', 'TMP', 'TEMP', 'SQLITE_TMPDIR'):
            require(environment[name] == stage['write_roots'][0] + '/runtime-temp',
                    'A native temporary directory escaped the declared output root')
        require(not any(name.startswith('PYTHON') or name.startswith('LD_') for name in environment),
                'Ambient interpreter or loader settings entered the worker')
        for name, expected in stage['output_sha256'].items():
            if name in compressed:
                require(compressed[name][1] == expected, 'A compressed output differs from its original receipt')
            else:
                require(digest(retained_path(name, original_workspace)) == expected, 'A retained output changed')
        prior_artifacts.update(stage['output_sha256'])
        summary = stage_summaries[stage['stage']]
        require(summary == {key: stage.get(key) for key in summary}, 'The summarized stage differs')
        expected_charge += controller['charged_cpu_seconds_upper_bound'] + stage['worker_cpu_seconds_charged_upper_bound']
        summaries.append(dict(stage=stage['stage'], status=stage['status'],
                              worker_charge=stage['worker_cpu_seconds_charged_upper_bound'],
                              controller_charge=controller['charged_cpu_seconds_upper_bound']))
    require(expected_charge == state['cpu_seconds_charged_upper_bound'] == review['complete_cpu_charge_sum'] == 44,
            'The complete synthetic CPU charge does not add up')
    require(prior_artifacts == state['artifact_files'], 'A retained output disappeared from the final inventory')
    require(state['elapsed_wall_ns'] == 35781219739 <= limits['wall_seconds'] * 10**9,
            'The final generic wall accounting differs')
    require(state['started_monotonic_ns'] <= state['task_disclosed_monotonic_ns']
            <= state['stages'][0]['monotonic_started_ns'], 'The permanent clock ordering changed')
    large = review['sqlite_atomic_stream_control']
    require(large['large_file_bytes'] == large['large_file_allocated_bytes'] == 1074790400
            > limits['controller_memory_bytes'], 'The chunked-hash regression did not exceed the controller limit')
    require(large['rollback_journal_bytes'] > 0 and large['temporary_files']
            and all(row['st_dev'] == state['filesystem_envelope']['st_dev'] for row in large['temporary_files']),
            'The native SQLite temporary-file control did not exercise the capped mount')
    require(len(large['native_sqlite_redirections_rejected']) == 5, 'A SQLite redirection control is missing')
    histories = []
    for version in range(1, 8):
        path = CODE / f'controls/runtime-v{version}/workspace/TRIAL.json'
        previous = load(path)
        histories.append(dict(version=version, state_sha256=digest(path),
            status=previous['status'], resource_compliant=previous.get('resource_compliant'),
            stage_statuses=[row['status'] for row in previous['stages']]))
    require(histories[2]['stage_statuses'] == ['accepted', 'reserved']
            and histories[2]['resource_compliant'] is False,
            'The interrupted v3 control was retroactively repaired')
    require(any(row['stage_statuses'] and any(value not in ('accepted', 'cancelled')
            for value in row['stage_statuses']) for row in histories), 'Earlier failures were omitted')
    return dict(schema='independent-streamed-runtime-v8-receipt-review-v1',
        passed_receipt_authentication=True, new_task_executed=False, production_controller_or_helper_imported=False,
        control_review_sha256=digest(review_path), archive_integrity_sha256=digest(archive_path),
        source_manifest_sha256=digest(manifest_path), final_state_sha256=digest(state_path),
        frozen_source_snapshots=snapshots, current_source_matches_control=current_match,
        independently_verified_package_files=len(all_files), independently_verified_package_bytes=byte_count,
        package_file_counts=package_counts, actual_dependency_roots_checked=True,
        actual_current_interpreter_checked=True, archive_files_verified=len(archive['files']),
        complete_uncompressed_artifact_bytes_verified=sum(item[0] for item in compressed.values()),
        stages=summaries, controller_invocations_checked=7, total_charged_cpu_seconds=expected_charge,
        retained_earlier_controls=histories, mathematical_gate_claim=False,
        scope='Read-only full source, installed-file, archive, compressed output, reservation, and receipt authentication. Static guarantees apply to the pinned trusted engine; no hostile-native sandbox or end-to-end discovery success is asserted.',
        reviewer_sha256=digest(Path(__file__).resolve()), processor_nanoseconds=time.process_time_ns()-cpu,
        elapsed_nanoseconds=time.monotonic_ns()-began)


if __name__ == '__main__':
    result = verify()
    output = HERE / 'runtime-v8-receipt-review.json'
    require(not output.exists(), 'Preserve earlier independent receipt reviews')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
