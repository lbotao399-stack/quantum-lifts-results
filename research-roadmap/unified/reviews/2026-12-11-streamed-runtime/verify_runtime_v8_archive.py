"""Read-only consistency audit of the retained synthetic runtime-v8 archive.

This is an implementation-author archive check, not an independent execution
of the runtime or of a quantum task. No production module is imported.
"""
from hashlib import sha256
import gzip
import json
from math import ceil
from pathlib import Path
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
CONTROL = ROOT / 'algorithms/pro_discovery_streamed_20261211/controls/runtime-v8'


def require(value, reason):
    if not value:
        raise AssertionError(reason)


def digest(path):
    value = sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def main():
    began, cpu = time.monotonic_ns(), time.process_time_ns()
    archive = load(CONTROL / 'ARCHIVE_INTEGRITY.json')
    expected_files = set(archive['files'])
    actual_files = {str(path.relative_to(CONTROL)) for path in CONTROL.rglob('*')
                    if path.is_file() and path.name != 'ARCHIVE_INTEGRITY.json'}
    require(expected_files == actual_files, 'The archive inventory differs')
    for name, expected in archive['files'].items():
        require(digest(CONTROL / name) == expected, 'Archived bytes differ: ' + name)
    review = load(CONTROL / 'review.json')
    manifest = load(CONTROL / 'SOURCE_MANIFEST.json')
    state = load(CONTROL / 'workspace/TRIAL.json')
    require(review['passed'] and not review['task_selected'] and review['score_claim'] == 0,
            'The generic control scope differs')
    require(digest(CONTROL / 'SOURCE_MANIFEST.json') == review['source_manifest_sha256']
            and digest(CONTROL / 'workspace/TRIAL.json') == review['runtime_state_sha256'],
            'A manifest or permanent state differs from its review')
    require(state['status'] == 'finished' and state['resource_compliant'], 'The control did not finish')
    require(manifest['sources'] == review['source_pins'], 'The source maps differ')
    for name, expected in manifest['sources'].items():
        require(digest(CONTROL / Path(name).name) == expected and digest(ROOT / name) == expected,
                'The archived or current source differs: ' + name)
    dependencies = manifest['installed_dependencies']
    require(dependencies == state['installed_dependencies'], 'The dependency manifest changed')
    require(len(dependencies['files']) == dependencies['file_count'] == 2348,
            'The complete dependency-file count differs')
    byte_count = 0
    for name, expected in dependencies['files'].items():
        path = Path(name)
        require(digest(path) == expected, 'An installed dependency changed: ' + name)
        byte_count += path.stat().st_size
    require(byte_count == dependencies['total_file_bytes'] == 195133213,
            'The complete dependency byte count differs')

    original = Path(archive['original_workspace'])
    compressed = {item['original_path']: item for item in archive['compressed_artifacts']}
    artifact_receipts = {}
    for name, expected in state['artifact_files'].items():
        retained = CONTROL / 'workspace' / Path(name).relative_to(original)
        if name in compressed:
            record = compressed[name]
            compressed_path = CONTROL / record['archived_path']
            require(digest(compressed_path) == record['compressed_sha256'], 'A compressed artifact differs')
            checksum, size = sha256(), 0
            with gzip.open(compressed_path, 'rb') as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b''):
                    checksum.update(block)
                    size += len(block)
            require(checksum.hexdigest() == expected == record['uncompressed_sha256']
                    and size == record['uncompressed_bytes'], 'The complete compressed artifact does not recover')
            artifact_receipts[name] = {'bytes': size, 'sha256': expected, 'decoded_completely': True}
        else:
            require(digest(retained) == expected, 'A retained trial artifact differs')
    by_stage = {item['identifier']: item for item in state['stages']}
    charged = state['start_controller']['charged_cpu_seconds_upper_bound']
    prior_artifacts = {}
    refused_before_worker = 0
    deadline = state['started_monotonic_ns'] + state['limits']['wall_seconds'] * 10**9
    for invocation in state['controller_invocations']:
        require(invocation['status'] != 'reserved'
                and invocation['permanent_wall_deadline_monotonic_ns'] == deadline
                and invocation['wall_alarm_seconds_remaining_at_checkpoint'] > 0,
                'An invocation lacks its finalized charge or permanent deadline')
        controller = invocation['controller']
        require(controller['charged_cpu_seconds_upper_bound'] >= ceil(controller['observed_cpu_seconds_at_checkpoint']) + 1
                and controller['final_RLIMIT_CPU_seconds'] < controller['charged_cpu_seconds_upper_bound'],
                'The controller charge does not bound its final hard CPU limit')
        if 'stage_identifier' in invocation:
            stage = by_stage[invocation['stage_identifier']]
            folder = CONTROL / 'workspace/stages' / stage['identifier']
            require(load(folder / 'run_receipt.json') == stage, 'The permanent stage and receipt differ')
            initial = load(folder / 'run_start.json')
            require(initial['status'] == 'reserved' and initial['accepted'] is False,
                    'A stage was accepted before it ran')
            context = load(folder / 'worker_context.json')
            require(context['artifact_files'] == prior_artifacts
                    and context['source_pins'] == state['source_pins']
                    and context['installed_dependencies'] == dependencies,
                    'A worker context admitted different inputs')
            require(context['cpu_seconds_charged_upper_bound']
                    == charged + invocation['controller_cpu_reservation'] + initial['total_cpu_reservation'],
                    'A complete worker/controller reservation was absent at launch')
            require(stage['controller'] == controller
                    and stage['worker_cpu_seconds_charged_upper_bound'] == ceil(stage['worker_cpu_seconds']),
                    'A measured worker charge or controller cross-reference differs')
            require(stage['worker_handshake']['RLIMIT_AS'] == state['limits']['worker_memory_bytes']
                    and stage['worker_handshake']['RLIMIT_CPU'] == stage['worker_RLIMIT_CPU_seconds'],
                    'The worker resource handshake differs')
            require(not stage['policy_blocks'] and not (folder / 'policy.jsonl').read_bytes(),
                    'A positive runtime control admitted a blocked input')
            environment = context['worker_environment']
            temporary = str(Path(stage['write_roots'][0]) / 'runtime-temp')
            require(all(environment[name] == temporary for name in ('TMPDIR', 'TMP', 'TEMP', 'SQLITE_TMPDIR')),
                    'A native temporary directory differs')
            require(not any(name.startswith('LD_') or name.startswith('PYTHON') for name in environment),
                    'Ambient startup variables entered the worker')
            prior_artifacts.update(stage['output_sha256'])
            charged += stage['worker_cpu_seconds_charged_upper_bound']
        elif invocation['action'].startswith('run:'):
            require(invocation['status'] == 'refused' and not invocation['accepted'],
                    'A pre-stage refusal was not preserved')
            refused_before_worker += 1
        charged += controller['charged_cpu_seconds_upper_bound']
    require(charged == state['cpu_seconds_charged_upper_bound'] == review['complete_cpu_charge_sum'] == 44,
            'The complete CPU charge sum differs')
    require(refused_before_worker == 1 and prior_artifacts == state['artifact_files'],
            'A refusal or complete artifact inventory is missing')
    limits = state['limits']
    require(limits['controller_memory_bytes'] + limits['worker_memory_bytes']
            + limits['tmpfs_file_data_memory_reservation_bytes'] == limits['aggregate_memory_bytes'],
            'The process and tmpfs memory bounds do not add up')
    require(state['filesystem_envelope']['filesystem_type'] == 'tmpfs'
            and state['filesystem_envelope']['capacity_bytes'] == limits['tmpfs_file_data_memory_reservation_bytes']
            <= limits['disk_bytes'], 'The physical file-data cap differs')
    receipt = {'schema': 'runtime-v8-retained-archive-consistency-v1', 'passed': True,
        'scope': 'Implementation-author read-only archive/charge consistency check; no controller, worker or quantum task was executed and no production module was imported.',
        'independent_runtime_execution': False, 'task_selected': False, 'score_claim': 0,
        'archive_integrity_sha256': digest(CONTROL / 'ARCHIVE_INTEGRITY.json'),
        'review_sha256': digest(CONTROL / 'review.json'),
        'state_sha256': digest(CONTROL / 'workspace/TRIAL.json'),
        'archive_files': len(expected_files), 'verified_dependency_files': len(dependencies['files']),
        'verified_dependency_bytes': byte_count, 'final_cpu_charge': charged,
        'final_elapsed_wall_ns': state['elapsed_wall_ns'], 'compressed_artifacts': artifact_receipts,
        'reviewer_source_sha256': digest(Path(__file__)),
        'reviewer_cpu_ns': time.process_time_ns() - cpu,
        'reviewer_wall_ns': time.monotonic_ns() - began}
    output = HERE / 'runtime-v8-archive-review.json'
    require(not output.exists(), 'The archive consistency receipt already exists')
    output.write_text(json.dumps(receipt, sort_keys=True, indent=2) + '\n')
    print(json.dumps(receipt, sort_keys=True))


if __name__ == '__main__':
    main()
