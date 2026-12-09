#!/usr/bin/env python3
"""One enforced resource envelope for every stage of a fresh exact trial.

The controller and worker have separate address-space caps whose sum is the
declared aggregate bound. A Linux seccomp filter forbids worker processes,
while allowing threads sharing the same address space. Source and artifact
inputs are authenticated; archived answer files are not admitted.
"""
from __future__ import annotations

import argparse
import ctypes
import datetime
import errno
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import runpy
import select
import signal
import subprocess
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MIB = 2 ** 20
MAXIMUM_FILE_PATHS = 144
MAXIMUM_FILE_BYTES = 64 * MIB


def install_file_budget(workspace, maximum_paths=MAXIMUM_FILE_PATHS,
                        maximum_bytes=MAXIMUM_FILE_BYTES):
    """Bound the complete reviewed Python write schedule, including logs.

    The kernel limits each regular file. The audit hook conservatively counts
    all existing and newly used regular-file paths and permits only closed-file
    replacement. Deleted-path allowances are never reclaimed during a process.
    Registered native arithmetic does not create files outside Python I/O.
    """
    workspace = Path(workspace).resolve()
    if maximum_paths < 1 or maximum_bytes < 1:
        raise ValueError('A positive complete file budget is required')
    old_soft, old_hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    effective = maximum_bytes if old_hard == resource.RLIM_INFINITY else min(maximum_bytes, old_hard)
    resource.setrlimit(resource.RLIMIT_FSIZE, (effective, effective))
    seen = {path.resolve() for path in workspace.rglob('*') if path.is_file()} if workspace.exists() else set()
    if len(seen) > maximum_paths or any(path.stat().st_size > effective for path in seen):
        raise RuntimeError('Existing trial files exceed the strict file budget')

    def path_of(value):
        if isinstance(value, int) or value is None:
            return None
        return Path(os.fsdecode(value)).resolve()

    def reserve(path):
        if path is None or not inside(path, workspace):
            return
        # A controller must also count every file produced by its preceding
        # worker. There is only one heavy worker and one locked controller.
        seen.update(item.resolve() for item in workspace.rglob('*') if item.is_file())
        seen.add(path)
        if len(seen) > maximum_paths:
            raise PermissionError('The strict complete file-path budget was exhausted')

    def is_open(path):
        if not path.exists() or not path.is_file():
            return False
        stat = path.stat()
        for name in os.listdir('/proc/self/fd'):
            try:
                current = os.fstat(int(name))
            except (OSError, ValueError):
                continue
            if (current.st_dev, current.st_ino) == (stat.st_dev, stat.st_ino):
                return True
        return False

    def audit(event, arguments):
        if event == 'open':
            path, mode, flags = path_of(arguments[0]), arguments[1], arguments[2]
            anonymous = getattr(os, 'O_TMPFILE', 0)
            if anonymous and isinstance(flags, int) and flags & anonymous == anonymous:
                if path is not None and inside(path, workspace):
                    raise PermissionError('Anonymous trial files cannot escape the path inventory')
            writing = (isinstance(mode, str) and any(character in mode for character in 'wax+')) or (
                isinstance(flags, int) and bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND)))
            if writing:
                reserve(path)
        elif event in ('os.link', 'os.symlink'):
            if any(path is not None and inside(path, workspace)
                   for path in map(path_of, arguments[:2])):
                raise PermissionError('Trial file aliases are outside the complete write schedule')
        elif event == 'os.remove':
            path = path_of(arguments[0])
            if path is not None and inside(path, workspace) and path.is_file():
                raise PermissionError('Trial files and failed artifacts must be retained')
        elif event == 'os.rename':
            source, target = path_of(arguments[0]), path_of(arguments[1])
            if source is not None and target is not None and (
                    inside(source, workspace) or inside(target, workspace)):
                if is_open(source) or is_open(target):
                    raise PermissionError('Replacing an open trial file would hide live disk allocation')
                if source.is_file():
                    reserve(target)

    sys.addaudithook(audit)
    return {'maximum_regular_file_paths': maximum_paths,
            'hard_per_file_bytes': effective,
            'aggregate_file_bytes_upper_bound': maximum_paths * effective,
            'retained_failed_files': True, 'closed_file_replacement_only': True,
            'scope': 'Complete registered Python write schedule; native arithmetic creates no files'}


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.new')
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + '\n')
    temporary.replace(path)


def inside(path, root):
    return path == root or path.is_relative_to(root)


def cpu_self():
    usage = resource.getrusage(resource.RUSAGE_SELF)
    return usage.ru_utime + usage.ru_stime


def cpu_children():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def workspace_bytes(workspace):
    return sum(path.stat().st_size for path in workspace.rglob('*') if path.is_file())


def source_map(path):
    value = json.loads(Path(path).read_text())
    entries = value.get('sources', value)
    if isinstance(entries, list):
        entries = {item['path']: item['sha256'] for item in entries}
    if not isinstance(entries, dict):
        raise ValueError('The source manifest must map exact repository paths to SHA256 hashes')
    result = {}
    forbidden = {'archive', 'archives', 'certificates', 'controls', 'private', 'highly_innovative'}
    for name, expected in entries.items():
        candidate = Path(name)
        candidate = (ROOT / candidate).resolve() if not candidate.is_absolute() else candidate.resolve()
        if not candidate.is_relative_to(ROOT):
            raise ValueError('Frozen generic source files must be in the repository')
        relative = candidate.relative_to(ROOT)
        if any(part.lower() in forbidden or 'highly_innovative' in part.lower() for part in relative.parts):
            raise ValueError('Archived answers and private material cannot be frozen as generic inputs')
        if not candidate.is_file() or digest(candidate) != expected:
            raise ValueError('A generic source file does not match its prospective hash: ' + str(relative))
        result[str(candidate)] = expected
    if str(Path(__file__).resolve()) not in result:
        raise ValueError('The resource wrapper itself must belong to the source freeze')
    dependency_roots = [str(Path(item).resolve()) for item in value.get('dependency_roots', [])]
    for name in dependency_roots:
        dependency = Path(name)
        if inside(ROOT, dependency) or dependency == Path('/'):
            raise ValueError('A dependency root cannot contain the repository or the entire filesystem')
    return result, dependency_roots


def unchanged(files):
    return all(Path(path).is_file() and digest(path) == expected for path, expected in files.items())


def take_lock(workspace):
    workspace.mkdir(parents=True, exist_ok=True)
    handle = (workspace / 'RUNTIME_LOCK').open('a')
    try:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        handle.close()
        raise RuntimeError('The trial already has a live controller or heavy worker')
    return handle


def controller_limits(memory_bytes, cpu_limit):
    resource.setrlimit(resource.RLIMIT_AS, (memory_bytes, memory_bytes))
    resource.setrlimit(resource.RLIMIT_CPU, (cpu_limit, cpu_limit))


def charge_controller(state, maximum=60):
    """Charge a hard upper bound including CPU after the final checkpoint."""
    charge = min(maximum, math.ceil(cpu_self()) + 2)
    if charge < math.ceil(cpu_self()) + 1:
        raise RuntimeError('Controller exhausted its reserved CPU allowance')
    hard = max(1, charge - 1)
    current_soft, current_hard = resource.getrlimit(resource.RLIMIT_CPU)
    if current_hard != resource.RLIM_INFINITY:
        hard = min(hard, current_hard)
    resource.setrlimit(resource.RLIMIT_CPU, (hard, hard))
    state['cpu_seconds_charged_upper_bound'] += charge
    return {'observed_cpu_seconds_at_checkpoint': cpu_self(),
            'charged_cpu_seconds_upper_bound': charge,
            'final_RLIMIT_CPU_seconds': hard}


def start(workspace, manifest, wall_seconds=3600, cpu_seconds=14400,
          memory_mib=16384, controller_memory_mib=1024, disk_mib=10240,
          generic_commit=None):
    began = time.monotonic_ns()
    workspace = Path(workspace).resolve()
    file_budget = install_file_budget(workspace)
    lock = take_lock(workspace)
    try:
        if any(path.name != 'RUNTIME_LOCK' for path in workspace.iterdir()):
            raise ValueError('A fresh trial workspace must be empty; archived answer inputs are not admitted')
        if not 128 <= controller_memory_mib < memory_mib or min(wall_seconds, cpu_seconds, disk_mib) <= 0:
            raise ValueError('Invalid resource envelope')
        if cpu_seconds < 8:
            raise ValueError('The synthetic envelope needs at least eight charged CPU seconds')
        cores = sorted(os.sched_getaffinity(0))[:4]
        os.sched_setaffinity(0, cores)
        controller_limits(controller_memory_mib * MIB, min(59, cpu_seconds - 2))
        pins, dependencies = source_map(manifest)
        if generic_commit is not None and (len(generic_commit) != 40 or any(c not in '0123456789abcdef' for c in generic_commit)):
            raise ValueError('Use the exact public generic-source commit identifier')
        state = {'schema': 'enforced-fresh-trial-runtime-v1', 'status': 'open',
            'started_utc': utc(), 'started_monotonic_ns': began,
            'task_disclosed_monotonic_ns': None, 'generic_commit': generic_commit,
            'source_manifest_sha256': digest(manifest), 'source_pins': pins,
            'dependency_roots': dependencies, 'affinity_cores': cores,
            'limits': {'wall_seconds': wall_seconds, 'cpu_seconds': cpu_seconds,
                'aggregate_memory_bytes': memory_mib * MIB,
                'controller_memory_bytes': controller_memory_mib * MIB,
                'worker_memory_bytes': (memory_mib - controller_memory_mib) * MIB,
                'disk_bytes': disk_mib * MIB, 'maximum_heavy_workers': 1},
            'cpu_seconds_charged_upper_bound': 0, 'artifact_files': {}, 'stages': [],
            'aggregate_memory_proof': 'Worker threads share one address space; seccomp prohibits worker process creation. Worker and controller hard RLIMIT_AS caps sum to the aggregate bound before the pinned stage CLI is released.',
            'strict_file_budget': file_budget,
            'score_claim': 0}
        state['start_controller'] = charge_controller(state, min(60, cpu_seconds - 1))
        save(workspace / 'TRIAL.json', state)
        return state
    finally:
        lock.close()


def install_process_filter():
    machine = platform.machine().lower()
    if machine in ('x86_64', 'amd64'):
        architecture, clone, clone3, prlimit, denied = 0xC000003E, 56, 435, 302, (57, 58, 59, 322, 160, 203)
    elif machine in ('aarch64', 'arm64'):
        architecture, clone, clone3, prlimit, denied = 0xC00000B7, 220, 435, 261, (221, 281, 164, 122)
    else:
        raise RuntimeError('No reviewed process-isolation syscall table for this architecture')
    class Filter(ctypes.Structure):
        _fields_ = [('code', ctypes.c_ushort), ('jt', ctypes.c_ubyte),
                    ('jf', ctypes.c_ubyte), ('k', ctypes.c_uint32)]
    class Program(ctypes.Structure):
        _fields_ = [('length', ctypes.c_ushort), ('filter', ctypes.POINTER(Filter))]
    instructions = [(0x20, 0, 0, 4), (0x15, 1, 0, architecture), (0x06, 0, 0, 0x80000000),
                    (0x20, 0, 0, 0)]
    # x32 shares the x86_64 audit architecture but tags syscall numbers.
    # Reject that alternate number space before comparing native calls.
    if machine in ('x86_64', 'amd64'):
        instructions.extend(((0x45, 0, 1, 0x40000000),
                             (0x06, 0, 0, 0x00050000 | errno.ENOSYS)))
    for number in denied:
        instructions.extend(((0x15, 0, 1, number), (0x06, 0, 0, 0x00050000 | errno.EPERM)))
    # prlimit64 with a null new-limit pointer is a read. A nonnull pointer
    # could alter a hard limit and is forbidden after installation.
    instructions.extend(((0x15, 0, 5, prlimit), (0x20, 0, 0, 32),
        (0x15, 0, 2, 0), (0x20, 0, 0, 36), (0x15, 1, 0, 0),
        (0x06, 0, 0, 0x00050000 | errno.EPERM), (0x20, 0, 0, 0)))
    # ENOSYS makes libc fall back from clone3 to the inspectable clone call.
    instructions.extend(((0x15, 0, 1, clone3), (0x06, 0, 0, 0x00050000 | errno.ENOSYS),
        (0x15, 0, 3, clone), (0x20, 0, 0, 16), (0x45, 1, 0, 0x00010000),
        (0x06, 0, 0, 0x00050000 | errno.EPERM), (0x06, 0, 0, 0x7FFF0000)))
    filters = (Filter * len(instructions))(*(Filter(*item) for item in instructions))
    program = Program(len(filters), filters)
    libc = ctypes.CDLL(None, use_errno=True)
    if libc.prctl(38, 1, 0, 0, 0) != 0 or libc.prctl(22, 2, ctypes.byref(program)) != 0:
        raise OSError(ctypes.get_errno(), 'Cannot install the required worker process-isolation filter')
    return {'enabled': True, 'architecture': machine, 'new_processes': 'denied',
            'exec': 'denied', 'resource_limit_changes': 'denied',
            'affinity_changes': 'denied', 'shared_address_space_threads': 'allowed'}


def install_input_policy(context, policy_fd):
    pinned = {Path(path).resolve() for path in context['source_pins']}
    artifacts = {Path(path).resolve() for path in context['artifact_files']}
    write_roots = [Path(path).resolve() for path in context['write_roots']]
    workspace = Path(context['workspace']).resolve()
    dependencies = [Path(path).resolve() for path in context['dependency_roots']]
    system_roots = [Path(sys.base_prefix).resolve(), Path('/usr/lib'), Path('/lib'),
                    Path('/proc'), Path('/sys'), Path('/usr/share/zoneinfo')]
    system_files = {Path('/dev/null'), Path('/dev/urandom'), Path('/dev/random'),
                    Path('/etc/ld.so.cache'), Path('/etc/localtime')}
    created = set()

    def reject(event, path):
        os.write(policy_fd, (json.dumps({'event': event, 'path': str(path), 'blocked': True}) + '\n').encode())
        raise PermissionError('The frozen trial input policy blocked ' + event + ': ' + str(path))

    def as_path(value):
        if isinstance(value, int) or value is None:
            return None
        return Path(os.fsdecode(value)).resolve()

    def can_write(path):
        return any(inside(path, root) for root in write_roots) and path not in artifacts

    def audit(event, args):
        if event in ('subprocess.Popen', 'os.fork', 'os.forkpty', 'os.posix_spawn', 'os.system', 'os.exec',
                     'socket.connect', 'socket.connect_ex', 'socket.getaddrinfo'):
            reject(event, args[0] if args else '')
        if event == 'open':
            path = as_path(args[0])
            if path is None:
                return
            mode, flags = args[1], args[2]
            writing = (isinstance(mode, str) and any(char in mode for char in 'wax+')) or (
                isinstance(flags, int) and bool(flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND)))
            if writing:
                if not can_write(path):
                    reject('write-outside-current-artifacts', path)
                created.add(path)
                return
            if path in pinned or path in artifacts or path in created or path in system_files:
                return
            if any(inside(path, root) for root in dependencies + system_roots):
                return
            if path.suffix == '.pyc' and path.is_relative_to(ROOT):
                # Importlib treats unavailable bytecode as a cache miss and
                # then reads the exact frozen Python source instead.
                raise PermissionError('Only frozen repository source, not mutable bytecode caches, is admitted')
            reject('unregistered-or-archived-input', path)
        elif event in ('os.remove', 'os.rmdir', 'os.mkdir', 'os.rename', 'os.link', 'os.symlink'):
            values = args[:2] if event in ('os.rename', 'os.link', 'os.symlink') else args[:1]
            for value in values:
                path = as_path(value)
                if path is not None and not can_write(path):
                    reject('filesystem-mutation-outside-current-artifacts', path)
    sys.addaudithook(audit)


def worker(context_path, ready_fd, gate_fd, policy_fd, command):
    context = json.loads(Path(context_path).read_text())
    os.sched_setaffinity(0, context['affinity_cores'])
    file_budget = install_file_budget(context['workspace'])
    isolation = install_process_filter()
    install_input_policy(context, policy_fd)
    os.write(ready_fd, (json.dumps({'isolation': isolation,
        'strict_file_budget': file_budget,
        'RLIMIT_AS': resource.getrlimit(resource.RLIMIT_AS)[0],
        'RLIMIT_CPU': resource.getrlimit(resource.RLIMIT_CPU)[0]}) + '\n').encode())
    os.close(ready_fd)
    if os.read(gate_fd, 1) != b'G':
        raise RuntimeError('The controller did not release the resource-limited worker')
    os.close(gate_fd)
    signal.signal(signal.SIGALRM, lambda signum, frame: os._exit(124))
    signal.setitimer(signal.ITIMER_REAL, context['worker_wall_seconds'])
    script = Path(command[0]).resolve()
    sys.path.insert(0, str(script.parent))
    sys.argv = [str(script), *command[1:]]
    runpy.run_path(str(script), run_name='__main__')


def run(workspace, stage, command, timeout_seconds=600, worker_cpu_seconds=None, write_roots=None):
    import psutil
    workspace = Path(workspace).resolve()
    file_budget = install_file_budget(workspace)
    lock = take_lock(workspace)
    state_path = workspace / 'TRIAL.json'
    state = json.loads(state_path.read_text())
    try:
        if state['status'] != 'open':
            raise ValueError('The trial envelope is not open')
        limits = state['limits']
        if file_budget['aggregate_file_bytes_upper_bound'] > limits['disk_bytes']:
            raise ValueError('The strict file bound exceeds the permanent aggregate disk budget')
        os.sched_setaffinity(0, state['affinity_cores'])
        remaining_cpu = limits['cpu_seconds'] - state['cpu_seconds_charged_upper_bound']
        elapsed = (time.monotonic_ns() - state['started_monotonic_ns']) / 10**9
        remaining_wall = limits['wall_seconds'] - elapsed
        if remaining_cpu < 8 or remaining_wall <= 3:
            raise RuntimeError('The permanent trial budget has no room for another stage')
        controller_reserve = min(60, max(3, remaining_cpu // 8))
        allowance = min(timeout_seconds, remaining_wall - 2)
        requested_cpu = math.ceil(4 * allowance) if worker_cpu_seconds is None else worker_cpu_seconds
        worker_hard_cpu = min(requested_cpu, remaining_cpu - controller_reserve - 1)
        if worker_hard_cpu < 1:
            raise RuntimeError('No worker CPU allowance remains')
        identifier = str(len(state['stages']) + 1).zfill(3) + '-' + stage + '-' + uuid.uuid4().hex[:8]
        audit_dir = workspace / 'stages' / identifier
        audit_dir.mkdir(parents=True)
        if state['task_disclosed_monotonic_ns'] is None:
            state['task_disclosed_monotonic_ns'] = time.monotonic_ns()
            state['task_disclosed_utc'] = utc()
        command = [str(Path(command[0]).resolve()), *command[1:]]
        roots = [Path(path).resolve() for path in (write_roots or [workspace / 'artifacts' / identifier])]
        if any(not inside(path, workspace / 'artifacts') for path in roots):
            raise ValueError('Worker output roots must be below the fresh trial artifacts directory')
        for path in roots:
            path.mkdir(parents=True, exist_ok=True)
        record = {'stage': stage, 'identifier': identifier, 'command': command,
            'utc_started': utc(), 'monotonic_started_ns': time.monotonic_ns(),
            'source_pins': state['source_pins'], 'write_roots': [str(path) for path in roots],
            'worker_wall_seconds': allowance, 'worker_RLIMIT_CPU_seconds': worker_hard_cpu,
            'controller_cpu_reservation': controller_reserve,
            'total_cpu_reservation': controller_reserve + worker_hard_cpu + 1,
            'status': 'reserved', 'accepted': False}
        state['cpu_seconds_charged_upper_bound'] += record['total_cpu_reservation']
        state['stages'].append(record)
        save(state_path, state)
        save(audit_dir / 'run_start.json', record)
        refusal = None
        if not unchanged(state['source_pins']):
            refusal = 'Frozen generic code changed before this stage'
        elif command[0] not in state['source_pins'] or not command[0].endswith('.py'):
            refusal = 'The requested Python entry point is not an exact frozen generic source'
        elif not unchanged(state['artifact_files']):
            refusal = 'A previously produced trial artifact changed'
        existing = {str(path.resolve()) for root in roots for path in root.rglob('*') if path.is_file()}
        if existing.difference(state['artifact_files']):
            refusal = 'Unregistered files were placed in the output roots before the stage'
        if refusal:
            controller_limits(limits['controller_memory_bytes'], controller_reserve - 1)
            state['cpu_seconds_charged_upper_bound'] -= record['total_cpu_reservation']
            record.update(status='refused', refusal=refusal,
                          controller=charge_controller(state, controller_reserve))
            save(audit_dir / 'run_receipt.json', record)
            save(state_path, state)
            return record
        context = {**state, 'workspace': str(workspace), 'write_roots': [str(path) for path in roots],
                   'worker_wall_seconds': allowance}
        save(audit_dir / 'worker_context.json', context)
        ready_read, ready_write = os.pipe()
        gate_read, gate_write = os.pipe()
        before_children = cpu_children()
        temporary_root = roots[0] / 'runtime-temp'
        temporary_root.mkdir(exist_ok=True)
        environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
            MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1',
            OPENBLAS_MAIN_FREE='1', TMPDIR=str(temporary_root), QUANTUM_TRIAL_ENVELOPE='1')
        def restrict_worker():
            resource.setrlimit(resource.RLIMIT_AS, (limits['worker_memory_bytes'], limits['worker_memory_bytes']))
            resource.setrlimit(resource.RLIMIT_CPU, (worker_hard_cpu, worker_hard_cpu))
            file_limit = min(limits['disk_bytes'], MAXIMUM_FILE_BYTES)
            resource.setrlimit(resource.RLIMIT_FSIZE, (file_limit, file_limit))
            os.sched_setaffinity(0, state['affinity_cores'])
        maximum_rss, maximum_cpu, maximum_disk, violation, handshake = 0, 0, 0, None, None
        with (audit_dir / 'stdout.log').open('w') as log, (audit_dir / 'policy.jsonl').open('wb') as policy:
            child = subprocess.Popen([sys.executable, '-B', str(Path(__file__).resolve()), '_worker',
                str(audit_dir / 'worker_context.json'), str(ready_write), str(gate_read), str(policy.fileno()), *command],
                stdout=log, stderr=subprocess.STDOUT, env=environment,
                pass_fds=(ready_write, gate_read, policy.fileno()), preexec_fn=restrict_worker)
            os.close(ready_write)
            os.close(gate_read)
            # The child blocks on a pipe before the pinned CLI. Both hard AS
            # limits are now active before any task computation is released.
            controller_limits(limits['controller_memory_bytes'], controller_reserve - 1)
            if select.select([ready_read], [], [], min(10, allowance))[0]:
                raw = os.read(ready_read, 16384)
                if raw:
                    handshake = json.loads(raw)
            os.close(ready_read)
            if handshake is None:
                violation = 'Worker resource-isolation handshake failed'
                child.kill()
            else:
                os.write(gate_write, b'G')
            os.close(gate_write)
            process = psutil.Process(child.pid)
            last_pin_check = 0
            while child.poll() is None:
                now = time.monotonic_ns()
                try:
                    descendants = process.children(recursive=True)
                    if descendants:
                        violation = 'Worker created an additional process despite the required isolation'
                    rss = psutil.Process().memory_info().rss + process.memory_info().rss
                    usage = process.cpu_times()
                    aggregate_cpu = cpu_self() + usage.user + usage.system
                    maximum_rss = max(maximum_rss, rss)
                    maximum_cpu = max(maximum_cpu, aggregate_cpu)
                except psutil.NoSuchProcess:
                    break
                maximum_disk = max(maximum_disk, workspace_bytes(workspace))
                if rss > limits['aggregate_memory_bytes']:
                    violation = 'Aggregate RSS exceeded its hard address-space envelope'
                if maximum_disk > limits['disk_bytes']:
                    violation = 'Aggregate workspace disk budget exceeded'
                if now - state['started_monotonic_ns'] > limits['wall_seconds'] * 10**9 - 10**9:
                    violation = 'Permanent global wall deadline reached'
                if now - record['monotonic_started_ns'] > allowance * 10**9:
                    violation = 'Per-stage wall deadline reached'
                prior_cpu = state['cpu_seconds_charged_upper_bound'] - record['total_cpu_reservation']
                if prior_cpu + aggregate_cpu > limits['cpu_seconds'] - 1:
                    violation = 'Aggregate charged and active CPU budget reached'
                if now - last_pin_check > 2 * 10**9:
                    if not unchanged(state['source_pins']):
                        violation = 'Frozen generic source changed during execution'
                    last_pin_check = now
                if violation:
                    child.kill()
                    break
                time.sleep(0.05)
            exit_code = child.wait()
        actual_worker_cpu = cpu_children() - before_children
        source_ok = unchanged(state['source_pins'])
        prior_artifacts_ok = unchanged(state['artifact_files'])
        blocked = [json.loads(line) for line in (audit_dir / 'policy.jsonl').read_text().splitlines() if line]
        worker_charge = math.ceil(actual_worker_cpu)
        state['cpu_seconds_charged_upper_bound'] -= record['total_cpu_reservation']
        state['cpu_seconds_charged_upper_bound'] += worker_charge
        controller_record = charge_controller(state, controller_reserve)
        final_disk_bytes = workspace_bytes(workspace)
        if final_disk_bytes > limits['disk_bytes']:
            violation = 'Aggregate workspace disk budget exceeded at the final checkpoint'
        accepted = exit_code == 0 and not violation and not blocked and source_ok and prior_artifacts_ok
        status = 'accepted' if accepted else ('blocked-input' if blocked else 'failed')
        if exit_code == 124 or (violation and 'deadline' in violation):
            status = 'timeout'
        produced = {str(path.resolve()): digest(path) for root in roots
                    for path in root.rglob('*') if path.is_file()}
        # Outputs of a failed computation remain available as explicitly
        # labelled partial artifacts, never as an accepted mathematical result.
        state['artifact_files'].update(produced)
        record.update(status=status, accepted=accepted, exit_code=exit_code,
            violation=violation, policy_blocks=blocked, source_files_unchanged=source_ok,
            prior_artifacts_unchanged=prior_artifacts_ok, worker_handshake=handshake,
            worker_cpu_seconds=actual_worker_cpu, worker_cpu_seconds_charged_upper_bound=worker_charge,
            controller=controller_record, wall_ns=time.monotonic_ns() - record['monotonic_started_ns'],
            maximum_observed_aggregate_RSS_bytes=maximum_rss,
            aggregate_RSS_peak_upper_bound_bytes=1024 * (
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
            aggregate_observed_CPU_high_water_seconds=maximum_cpu,
            aggregate_disk_high_water_bytes=max(maximum_disk, final_disk_bytes),
            output_sha256=produced)
        save(audit_dir / 'run_receipt.json', record)
        state['elapsed_wall_ns'] = time.monotonic_ns() - state['started_monotonic_ns']
        save(state_path, state)
        return record
    finally:
        lock.close()


def finish(workspace):
    workspace = Path(workspace).resolve()
    file_budget = install_file_budget(workspace)
    lock = take_lock(workspace)
    try:
        state = json.loads((workspace / 'TRIAL.json').read_text())
        if state['status'] != 'open':
            raise ValueError('The trial has already been finished')
        remaining = state['limits']['cpu_seconds'] - state['cpu_seconds_charged_upper_bound']
        if remaining < 3:
            raise RuntimeError('No conservative controller CPU allowance remains for finalization')
        os.sched_setaffinity(0, state['affinity_cores'])
        controller_limits(state['limits']['controller_memory_bytes'], min(59, remaining - 1))
        state['finish_controller'] = charge_controller(state, min(60, remaining))
        state['elapsed_wall_ns'] = time.monotonic_ns() - state['started_monotonic_ns']
        state['finished_utc'] = utc()
        state['source_files_unchanged'] = unchanged(state['source_pins'])
        state['artifacts_unchanged'] = unchanged(state['artifact_files'])
        state['workspace_bytes'] = workspace_bytes(workspace)
        state['strict_file_budget'] = file_budget
        state['resource_compliant'] = (state['elapsed_wall_ns'] <= state['limits']['wall_seconds'] * 10**9
            and state['cpu_seconds_charged_upper_bound'] <= state['limits']['cpu_seconds']
            and state['workspace_bytes'] <= state['limits']['disk_bytes']
            and state['source_files_unchanged'] and state['artifacts_unchanged']
            and all(stage['status'] != 'reserved' and not stage.get('violation') for stage in state['stages']))
        state['status'] = 'finished'
        save(workspace / 'TRIAL.json', state)
        return state
    finally:
        lock.close()


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '_worker':
        worker(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6:])
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        sub = parser.add_subparsers(dest='action', required=True)
        begin = sub.add_parser('start')
        begin.add_argument('--workspace', type=Path, required=True)
        begin.add_argument('--source-manifest', type=Path, required=True)
        begin.add_argument('--wall-seconds', type=int, default=3600)
        begin.add_argument('--cpu-seconds', type=int, default=14400)
        begin.add_argument('--memory-mib', type=int, default=16384)
        begin.add_argument('--controller-memory-mib', type=int, default=1024)
        begin.add_argument('--disk-mib', type=int, default=10240)
        begin.add_argument('--generic-commit')
        execute = sub.add_parser('run')
        execute.add_argument('--workspace', type=Path, required=True)
        execute.add_argument('--stage', required=True)
        execute.add_argument('--timeout-seconds', type=float, default=600)
        execute.add_argument('--worker-cpu-seconds', type=int)
        execute.add_argument('--write-root', type=Path, action='append')
        execute.add_argument('command', nargs=argparse.REMAINDER)
        end = sub.add_parser('finish')
        end.add_argument('--workspace', type=Path, required=True)
        args = parser.parse_args()
        try:
            if args.action == 'start':
                result = start(args.workspace, args.source_manifest, args.wall_seconds, args.cpu_seconds,
                    args.memory_mib, args.controller_memory_mib, args.disk_mib, args.generic_commit)
            elif args.action == 'run':
                command = args.command[1:] if args.command and args.command[0] == '--' else args.command
                if not command:
                    parser.error('A frozen Python entry point is required after --')
                result = run(args.workspace, args.stage, command, args.timeout_seconds,
                    args.worker_cpu_seconds, args.write_root)
            else:
                result = finish(args.workspace)
            print(json.dumps({key: result[key] for key in result if key in
                ('schema', 'status', 'accepted', 'stage', 'exit_code', 'violation', 'resource_compliant',
                 'elapsed_wall_ns', 'cpu_seconds_charged_upper_bound', 'refusal')}), flush=True)
            if args.action == 'run' and not result.get('accepted'):
                sys.exit(2)
        except Exception as error:
            print(json.dumps({'status': 'refused', 'error': type(error).__name__, 'reason': str(error)}), flush=True)
            sys.exit(2)
