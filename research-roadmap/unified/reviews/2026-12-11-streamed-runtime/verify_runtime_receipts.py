"""Independent read-only authentication of the generic runtime-v4 controls.

No runtime controller, worker, discovery task, or native mathematical kernel
is launched. The verifier does not import the production dependency helper.
"""
from collections import Counter
import csv
from hashlib import sha256
from importlib import metadata, util
import io
import json
from math import ceil
from pathlib import Path
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
CODE = ROOT / 'algorithms/pro_discovery_streamed_20261211'
CONTROL = CODE / 'controls/runtime-v4'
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

    first_arguments = review['operations'][0]['arguments']
    original_workspace = Path(first_arguments[first_arguments.index('--workspace') + 1])
    require(state['status'] == 'finished' and state['resource_compliant'] is True,
            'The generic v4 resource envelope did not finalize successfully')
    require(len(state['stages']) == len(review['stages']) == 3, 'The generic stage inventory differs')
    require([entry['status'] for entry in state['stages']] == ['accepted', 'cancelled', 'cancelled'],
            'A generic cancellation is missing or promoted to acceptance')
    expected_charge = state['start_controller']['charged_cpu_seconds_upper_bound']
    prior_artifacts, summaries = {}, []
    for stage, summary in zip(state['stages'], review['stages']):
        audit = CONTROL / 'workspace/stages' / stage['identifier']
        require(load(audit / 'run_receipt.json') == stage, 'A stage receipt differs from the permanent state')
        reserved, context = load(audit / 'run_start.json'), load(audit / 'worker_context.json')
        require(reserved['status'] == 'reserved' and reserved['accepted'] is False,
                'A stage was not reserved before its worker ran')
        for key in ('identifier', 'stage', 'command', 'source_pins', 'write_roots',
                    'worker_wall_seconds', 'worker_RLIMIT_CPU_seconds',
                    'controller_cpu_reservation', 'total_cpu_reservation', 'monotonic_started_ns'):
            require(reserved[key] == stage[key], 'A reserved stage field changed: ' + key)
        require(context['source_pins'] == state['source_pins']
                and context['installed_dependencies'] == installed
                and context['artifact_files'] == prior_artifacts,
                'A worker received an incorrect generic source/artifact context')
        require(context['cpu_seconds_charged_upper_bound']
                == expected_charge + stage['total_cpu_reservation'],
                'A worker was released without its full permanent CPU reservation')
        require(stage['worker_cpu_seconds_charged_upper_bound'] == ceil(stage['worker_cpu_seconds']),
                'The reaped worker CPU was not conservatively rounded')
        controller = stage['controller']
        require(controller['charged_cpu_seconds_upper_bound']
                >= ceil(controller['observed_cpu_seconds_at_checkpoint']) + 1
                and controller['final_RLIMIT_CPU_seconds']
                < controller['charged_cpu_seconds_upper_bound'],
                'Controller finalization CPU lacks a conservative reserve')
        expected_charge += stage['worker_cpu_seconds_charged_upper_bound']
        expected_charge += controller['charged_cpu_seconds_upper_bound']
        require(stage['worker_handshake']['RLIMIT_AS'] == state['limits']['worker_memory_bytes']
                and stage['worker_handshake']['RLIMIT_CPU'] == stage['worker_RLIMIT_CPU_seconds']
                and stage['worker_handshake']['isolation']['enabled'] is True,
                'The worker resource handshake differs from its reservation')
        require(not stage['violation'] and not stage['policy_blocks']
                and stage['source_files_unchanged'] and stage['prior_artifacts_unchanged']
                and stage['installed_dependencies_unchanged'], 'A v4 control contains an unresolved violation')
        require(not (audit / 'policy.jsonl').read_bytes(), 'A v4 input-policy rejection was omitted')
        if stage['status'] == 'accepted':
            require(stage['accepted'] is True and stage['exit_code'] == 0 and stage['cancellation'] is None,
                    'The generic accepted stage is inconsistent')
        else:
            require(stage['accepted'] is False and stage['exit_code'] == -9
                    and stage['cancellation']['origin']
                    == ('controller-standard-input' if stage['stage'] == 'stdin-cancel' else 'controller-signal'),
                    'A cancellation was not explicitly measured, reaped, and finalized')
        for name, expected in stage['output_sha256'].items():
            path = retained_path(name, original_workspace)
            require(digest(path) == expected, 'A retained generic output changed')
            require(load(path)['task_selected'] is False, 'A control output contains a selected task')
        prior_artifacts.update(stage['output_sha256'])
        require(summary == {key: stage.get(key) for key in summary}, 'A review stage summary differs')
        summaries.append({'stage': stage['stage'], 'status': stage['status'],
                          'worker_charge': stage['worker_cpu_seconds_charged_upper_bound'],
                          'controller_charge': controller['charged_cpu_seconds_upper_bound'],
                          'artifacts_verified': len(stage['output_sha256'])})
    expected_charge += state['finish_controller']['charged_cpu_seconds_upper_bound']
    require(expected_charge == state['cpu_seconds_charged_upper_bound'] == 27,
            'The complete synthetic CPU charge does not add up')
    require(prior_artifacts == state['artifact_files'], 'A trial artifact disappeared from the final inventory')
    require(state['started_monotonic_ns'] <= state['task_disclosed_monotonic_ns']
            <= state['stages'][0]['monotonic_started_ns'], 'The permanent control clock changed ordering')
    require(state['elapsed_wall_ns'] == 19077227872
            and state['elapsed_wall_ns'] <= state['limits']['wall_seconds'] * 10 ** 9,
            'The generic final wall accounting differs')

    history = []
    for version in ('runtime-v1', 'runtime-v2', 'runtime-v3'):
        path = CODE / 'controls' / version / 'workspace/TRIAL.json'
        old = load(path)
        history.append({'version': version, 'state_sha256': digest(path),
                        'resource_compliant': old['resource_compliant'],
                        'stage_statuses': [stage['status'] for stage in old['stages']]})
    require(history[0]['stage_statuses'] == ['blocked-input']
            and history[1]['stage_statuses'] == ['blocked-input', 'cancelled']
            and history[2]['stage_statuses'] == ['accepted', 'reserved']
            and history[2]['resource_compliant'] is False,
            'The retained earlier failed controls changed status')
    return {'schema': 'independent-streamed-runtime-v4-receipt-review-v1',
            'passed_receipt_authentication': True, 'full_envelope_approval': False,
            'new_task_executed': False, 'production_controller_or_helper_imported': False,
            'control_review_sha256': digest(review_path),
            'source_manifest_sha256': digest(manifest_path), 'final_state_sha256': digest(state_path),
            'frozen_source_snapshots': snapshots, 'current_source_matches_control': current_match,
            'independently_verified_package_files': 2348,
            'independently_verified_package_bytes': byte_count,
            'package_file_counts': package_counts, 'actual_dependency_roots_checked': True,
            'actual_current_interpreter_checked': True,
            'stages': summaries, 'total_charged_cpu_seconds': expected_charge,
            'retained_failed_controls': history,
            'scope': 'Read-only source/receipt and full installed-file authentication. Static runtime guarantees are assessed separately; successful generic controls are not an end-to-end discovery certificate.',
            'reviewer_sha256': digest(Path(__file__).resolve()),
            'processor_nanoseconds': time.process_time_ns() - cpu,
            'elapsed_nanoseconds': time.monotonic_ns() - began}


if __name__ == '__main__':
    result = verify()
    output = HERE / 'runtime-v4-receipt-review.json'
    require(not output.exists(), 'Preserve earlier independent receipt reviews')
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
