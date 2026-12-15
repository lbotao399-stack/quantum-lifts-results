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

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dependency_manifest import verify as verify_dependencies

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MIB = 2 ** 20


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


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
    total = 0
    for path in workspace.rglob('*'):
        try:
            if path.is_file():
                total += path.stat().st_size
        except FileNotFoundError:
            # A concurrently deleted SQLite journal has no retained extent.
            # The kernel filesystem cap separately bounds its transient data.
            continue
    return total


def filesystem_envelope(workspace, disk_bytes, expected=None):
    """A kernel-capped mount bounds transient allocated task file data."""
    workspace = Path(workspace).resolve()
    candidates = []
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        fields = line.split()
        separator = fields.index('-')
        mount = Path(fields[4].replace('\\040', ' ').replace('\\011', '\t').replace('\\134', '\\')).resolve()
        if inside(workspace, mount):
            candidates.append((len(mount.parts), fields, separator, mount))
    if not candidates:
        raise RuntimeError('The workspace mount is not identifiable')
    _, fields, separator, mount = max(candidates, key=lambda row: row[0])
    geometry = os.statvfs(workspace)
    capacity = geometry.f_blocks * geometry.f_frsize
    if fields[separator + 1] != 'tmpfs' or capacity <= 0 or capacity > disk_bytes:
        raise ValueError('Use a tmpfs workspace whose entire kernel capacity is within the declared disk limit')
    result = {'mount_id': fields[0], 'device': fields[2], 'mount_path': str(mount),
        'filesystem_type': fields[separator + 1], 'st_dev': workspace.stat().st_dev,
        'capacity_bytes': capacity, 'block_bytes': geometry.f_frsize,
        'scope': 'Hard mount capacity bounds physically allocated file data, including transient journals. Logical sizes are checked separately. This is not a bound on kernel/slab metadata.'}
    if expected is not None and result != expected:
        raise RuntimeError('The authenticated workspace filesystem envelope changed')
    return result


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
    installed = value.get('installed_dependencies')
    if installed is None:
        raise ValueError('A complete installed mathematical-package manifest is required')
    verify_dependencies(installed)
    helper = str(HERE / 'dependency_manifest.py')
    if helper not in result:
        raise ValueError('The dependency verifier must belong to the same source freeze')
    dependency_roots = [str(Path(item).resolve()) for item in installed['package_roots']]
    for name in dependency_roots:
        dependency = Path(name)
        if inside(ROOT, dependency) or dependency == Path('/'):
            raise ValueError('A dependency root cannot contain the repository or the entire filesystem')
    return result, dependency_roots, installed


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


def preflight_limits(state, reserve, remaining):
    """Kernel-enforced soft limits, with room for the one child to tighten its own limits."""
    limits = state['limits']
    signal.signal(signal.SIGXCPU, signal.SIG_DFL)
    resource.setrlimit(resource.RLIMIT_AS, (limits['controller_memory_bytes'],
        max(limits['controller_memory_bytes'], limits['worker_memory_bytes'])))
    resource.setrlimit(resource.RLIMIT_CPU, (reserve - 1, max(reserve - 1, remaining)))


def permanent_wall_alarm(state):
    """Enforce the same deadline during imports, hashing, finalization and work."""
    deadline = state['started_monotonic_ns'] + state['limits']['wall_seconds'] * 10**9
    remaining = max(1, deadline - time.monotonic_ns())
    signal.signal(signal.SIGALRM, signal.SIG_DFL)
    signal.setitimer(signal.ITIMER_REAL, remaining / 10**9)
    return deadline


def dependency_paths(installed):
    """The isolated controller admits only the prospectively attested roots."""
    for name in installed['package_roots']:
        path = str(Path(name).resolve())
        if path not in sys.path:
            sys.path.append(path)


def reserve_invocation(state, state_path, action):
    """Persist CPU liability before any task-dependent stage preflight."""
    if state['status'] != 'open':
        raise ValueError('The trial envelope is not open')
    remaining = state['limits']['cpu_seconds'] - state['cpu_seconds_charged_upper_bound']
    reserve = max(3, min(60, remaining // 8))
    invocation = {'identifier': str(len(state['controller_invocations']) + 1).zfill(3),
        'action': action, 'status': 'reserved', 'accepted': False,
        'utc_started': utc(), 'monotonic_started_ns': time.monotonic_ns(),
        'remaining_cpu_seconds_at_entry': remaining,
        'controller_cpu_reservation': reserve}
    state['controller_invocations'].append(invocation)
    state['cpu_seconds_charged_upper_bound'] += reserve
    save(state_path, state)
    return invocation


def finalize_invocation(state, state_path, invocation, status, accepted=False, persist=True):
    reserve = invocation['controller_cpu_reservation']
    state['cpu_seconds_charged_upper_bound'] -= reserve
    invocation['controller'] = charge_controller(state, reserve)
    invocation.update(status=status, accepted=bool(accepted),
        wall_alarm_seconds_remaining_at_checkpoint=signal.getitimer(signal.ITIMER_REAL)[0],
        wall_ns=time.monotonic_ns() - invocation['monotonic_started_ns'])
    state['elapsed_wall_ns'] = time.monotonic_ns() - state['started_monotonic_ns']
    if persist:
        save(state_path, state)
    return invocation['controller']


def worker_environment(state, temporary_root):
    """No ambient Python, loader, SQLite or application configuration enters."""
    result = {'LANG': 'C.UTF-8', 'LC_ALL': 'C.UTF-8', 'TZ': 'UTC',
        'OMP_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1',
        'MKL_NUM_THREADS': '1', 'NUMEXPR_NUM_THREADS': '1',
        'OPENBLAS_MAIN_FREE': '1', 'QUANTUM_TRIAL_ENVELOPE': '1',
        'TMPDIR': str(temporary_root), 'TMP': str(temporary_root),
        'TEMP': str(temporary_root), 'SQLITE_TMPDIR': str(temporary_root)}
    for name in ('QUANTUM_NATIVE_COEFFICIENT_LIBRARY', 'QUANTUM_NATIVE_EDGE_LIBRARY'):
        if os.environ.get(name):
            path = str(Path(os.environ[name]).resolve())
            if path not in state['source_pins']:
                raise ValueError('An ambient native-library path is not prospectively pinned: ' + name)
            result[name] = path
    return result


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
    lock = take_lock(workspace)
    try:
        if any(path.name != 'RUNTIME_LOCK' for path in workspace.iterdir()):
            raise ValueError('A fresh trial workspace must be empty; archived answer inputs are not admitted')
        if not 128 <= controller_memory_mib < memory_mib or min(wall_seconds, cpu_seconds, disk_mib) <= 0:
            raise ValueError('Invalid resource envelope')
        if cpu_seconds < 8:
            raise ValueError('The synthetic envelope needs at least eight charged CPU seconds')
        permanent_wall_alarm({'started_monotonic_ns': began, 'limits': {'wall_seconds': wall_seconds}})
        filesystem = filesystem_envelope(workspace, disk_mib * MIB)
        worker_memory = (memory_mib - controller_memory_mib) * MIB - filesystem['capacity_bytes']
        if worker_memory < 128 * MIB:
            raise ValueError('The memory allowance cannot reserve the complete tmpfs plus both process limits')
        cores = sorted(os.sched_getaffinity(0))[:4]
        os.sched_setaffinity(0, cores)
        controller_limits(controller_memory_mib * MIB, min(59, cpu_seconds - 2))
        dependency_paths(json.loads(Path(manifest).read_text())['installed_dependencies'])
        pins, dependencies, installed = source_map(manifest)
        if generic_commit is not None and (len(generic_commit) != 40 or any(c not in '0123456789abcdef' for c in generic_commit)):
            raise ValueError('Use the exact public generic-source commit identifier')
        state = {'schema': 'enforced-fresh-trial-runtime-v3', 'status': 'open',
            'started_utc': utc(), 'started_monotonic_ns': began,
            'task_disclosed_monotonic_ns': None, 'generic_commit': generic_commit,
            'source_manifest_sha256': digest(manifest),
            'worker_parent_death_signal': 'SIGKILL', 'source_pins': pins,
            'dependency_roots': dependencies, 'affinity_cores': cores,
            'installed_dependencies': installed,
            'filesystem_envelope': filesystem,
            'cancellation_protocol': 'Send SIGINT/SIGTERM to this controller, or a JSON line with action cancel and a reason on its standard input. The controller kills and reaps only its registered worker and finalizes the original reserved stage; no clock reset.',
            'limits': {'wall_seconds': wall_seconds, 'cpu_seconds': cpu_seconds,
                'aggregate_memory_bytes': memory_mib * MIB,
                'controller_memory_bytes': controller_memory_mib * MIB,
                'worker_memory_bytes': worker_memory,
                'tmpfs_file_data_memory_reservation_bytes': filesystem['capacity_bytes'],
                'disk_bytes': disk_mib * MIB, 'maximum_heavy_workers': 1, 'monitor_interval_seconds': 0.5},
            'cpu_seconds_charged_upper_bound': 0, 'artifact_files': {}, 'stages': [],
            'controller_invocations': [],
            'startup_isolation': 'Both controller and worker require -I -S -B; only exact frozen package roots are added after startup. The worker receives an explicit environment allowlist.',
            'preflight_limits': 'Before fork the controller soft AS and CPU limits enforce its reservation, while hard limits permit the one child to install its own declared limits. The controller hard limits are lowered before the worker gate is released. SIGXCPU is not caught or disabled.',
            'permanent_wall_enforcement': 'The controller sets an unhandled SIGALRM for the original permanent deadline before preflight and preserves it through final artifact hashing. Expiry leaves reserved state unaccepted and triggers worker parent-death cleanup.',
            'input_policy_scope': 'The Python audit policy and frozen native-source review enforce prospective provenance for this trusted engine. This is not an operating-system sandbox against hostile native code. The standard library, kernel, and unbundled system libraries are stated environment assumptions.',
            'aggregate_memory_proof': 'Worker threads share one address space; seccomp prohibits worker processes. Worker and controller hard RLIMIT_AS caps plus the entire capped tmpfs capacity sum to the aggregate allowance before the pinned CLI is released. This covers process address spaces and task file data, not all kernel/slab metadata.',
            'score_claim': 0}
        state['start_controller'] = charge_controller(state, min(60, cpu_seconds - 1))
        save(workspace / 'TRIAL.json', state)
        return state
    finally:
        lock.close()


def install_process_filter():
    machine = platform.machine().lower()
    if machine in ('x86_64', 'amd64'):
        architecture, clone, clone3, prlimit, denied = 0xC000003E, 56, 435, 302, (57, 58, 59, 322, 160, 203, 165, 166, 272, 308, 428, 429, 430, 431, 432, 442)
    elif machine in ('aarch64', 'arm64'):
        architecture, clone, clone3, prlimit, denied = 0xC00000B7, 220, 435, 261, (221, 281, 164, 122, 40, 39, 97, 268, 428, 429, 430, 431, 432, 442)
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
        (0x15, 0, 5, clone), (0x20, 0, 0, 16), (0x45, 0, 1, 0x7E020000),
        (0x06, 0, 0, 0x00050000 | errno.EPERM), (0x45, 1, 0, 0x00010000),
        (0x06, 0, 0, 0x00050000 | errno.EPERM), (0x06, 0, 0, 0x7FFF0000)))
    filters = (Filter * len(instructions))(*(Filter(*item) for item in instructions))
    program = Program(len(filters), filters)
    libc = ctypes.CDLL(None, use_errno=True)
    if libc.prctl(38, 1, 0, 0, 0) != 0 or libc.prctl(22, 2, ctypes.byref(program)) != 0:
        raise OSError(ctypes.get_errno(), 'Cannot install the required worker process-isolation filter')
    return {'enabled': True, 'architecture': machine, 'new_processes': 'denied',
            'exec': 'denied', 'resource_limit_changes': 'denied',
            'mount_and_namespace_changes': 'denied',
            'affinity_changes': 'denied', 'shared_address_space_threads': 'allowed'}


def install_input_policy(context, policy_fd):
    pinned = {Path(path).resolve() for path in context['source_pins']}
    artifacts = {Path(path).resolve() for path in context['artifact_files']}
    write_roots = [Path(path).resolve() for path in context['write_roots']]
    workspace = Path(context['workspace']).resolve()
    dependencies = [Path(path).resolve() for path in context['dependency_roots']]
    dependency_files = {Path(path).resolve() for path in context['installed_dependencies']['files']}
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
        if not any(inside(path, root) for root in write_roots) or path in artifacts:
            return False
        ancestor = path
        while not ancestor.exists():
            if ancestor == ancestor.parent:
                return False
            ancestor = ancestor.parent
        return ancestor.stat().st_dev == context['filesystem_envelope']['st_dev']

    def audit(event, args):
        if event == 'sqlite3.connect':
            value = os.fsdecode(args[0])
            if value == ':memory:':
                return
            if value.startswith('file:'):
                from urllib.parse import urlsplit, unquote, parse_qs
                parsed = urlsplit(value)
                path = Path(unquote(parsed.path)).resolve()
                if parsed.netloc not in ('', 'localhost'):
                    reject('unregistered-native-sqlite-authority', value)
                readonly = parse_qs(parsed.query).get('mode') == ['ro']
            else:
                path, readonly = Path(value).resolve(), False
            if readonly and (path in pinned or path in artifacts or path in created):
                return
            if not can_write(path):
                reject('unregistered-native-sqlite-path', path)
            created.add(path)
            return
        if event in ('ctypes.dlopen', 'import'):
            value = args[0] if event == 'ctypes.dlopen' else args[1]
            if value is not None and isinstance(value, (str, bytes)):
                if event == 'ctypes.dlopen' and not Path(os.fsdecode(value)).is_absolute():
                    reject('unregistered-relative-native-library', value)
                path = as_path(value)
                if path.is_file() and (event == 'ctypes.dlopen' or path.suffix in ('.so', '.dll', '.dylib', '.pyd')):
                    if path not in pinned and path not in dependency_files and (
                            any(inside(path, root) for root in dependencies)
                            or not any(inside(path, root) for root in system_roots)):
                        reject('unregistered-native-library', path)
        if event in ('subprocess.Popen', 'os.fork', 'os.forkpty', 'os.posix_spawn', 'os.system', 'os.exec',
                     'socket.connect', 'socket.connect_ex', 'socket.getaddrinfo',
                     'sqlite3.load_extension'):
            reject(event, args[0] if args else '')
        if event == 'sqlite3.enable_load_extension' and args[1]:
            reject(event, 'extension loading is not an admitted trial operation')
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
            if path in dependency_files:
                return
            if any(inside(path, root) for root in dependencies):
                if path.suffix == '.pyc':
                    raise PermissionError('Only frozen mathematical-package source, not mutable bytecode caches, is admitted')
                if not path.exists():
                    # Installed metadata readers may probe an absent optional
                    # direct_url.json. No bytes can enter from a missing file.
                    # An existing, unpinned package file still fails below.
                    raise FileNotFoundError(errno.ENOENT, 'Absent optional dependency input', str(path))
                reject('unregistered-mathematical-dependency', path)
            if any(inside(path, root) for root in system_roots):
                return
            if path.suffix == '.pyc' and path.is_relative_to(ROOT):
                # Importlib treats unavailable bytecode as a cache miss and
                # then reads the exact frozen Python source instead.
                raise PermissionError('Only frozen repository source, not mutable bytecode caches, is admitted')
            reject('unregistered-or-archived-input', path)
        elif event in ('os.remove', 'os.rmdir', 'os.mkdir', 'os.rename', 'os.link', 'os.symlink'):
            if event == 'os.symlink':
                reject('artifact-symlink', args[0])
            values = args[:2] if event in ('os.rename', 'os.link', 'os.symlink') else args[:1]
            if event == 'os.mkdir':
                descriptors = args[2:3]
            elif event in ('os.rename', 'os.link', 'os.symlink'):
                descriptors = args[2:4]
            else:
                descriptors = args[1:2]
            if any(value not in (None, -1) for value in descriptors):
                reject('artifact-relative-directory-descriptor', event)
            for value in values:
                path = as_path(value)
                if path is not None and not can_write(path):
                    reject('filesystem-mutation-outside-current-artifacts', path)
            if event in ('os.rename', 'os.link'):
                source, destination = map(as_path, args[:2])
                if source == destination:
                    return
                moved = {path for path in created if inside(path, source)}
                if source.is_file() and source not in created:
                    reject('unregistered-artifact-move-source', source)
                created.update(destination / path.relative_to(source) for path in moved)
                if event == 'os.rename':
                    created.difference_update(moved)
    sys.addaudithook(audit)


def worker(context_path, ready_fd, gate_fd, policy_fd, command):
    context = json.loads(Path(context_path).read_text())
    # -I -S excludes user/environment startup code and site hooks. Add only
    # prospectively attested package roots before enforcing their file list.
    sys.path.extend(context['dependency_roots'])
    os.sched_setaffinity(0, context['affinity_cores'])
    isolation = install_process_filter()
    install_input_policy(context, policy_fd)
    os.write(ready_fd, (json.dumps({'isolation': isolation,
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
    workspace = Path(workspace).resolve()
    lock = take_lock(workspace)
    state_path = workspace / 'TRIAL.json'
    state = json.loads(state_path.read_text())
    cancellation = None
    control_buffer = b''
    control_open = True
    previous_handlers = {}
    child = None
    invocation = None
    record = None
    audit_dir = None
    worker_reserved = False
    worker_launch_attempted = False
    before_children = cpu_children()

    def request_cancel(reason, origin):
        nonlocal cancellation
        if cancellation is None:
            cancellation = {'reason': str(reason)[:4096], 'origin': origin,
                'utc': utc(), 'monotonic_ns': time.monotonic_ns()}

    def receive_signal(signum, frame):
        request_cancel(signal.Signals(signum).name, 'controller-signal')

    def read_control():
        nonlocal control_buffer, control_open
        if not control_open:
            return
        try:
            descriptor = sys.stdin.fileno()
            ready = select.select([descriptor], [], [], 0)[0]
            if not ready:
                return
            data = os.read(descriptor, 8192)
            if not data:
                control_open = False
                return
            control_buffer += data
            if len(control_buffer) > 8192:
                request_cancel('Control input exceeded its fixed bound', 'invalid-control-input')
                control_buffer = b''
            while b'\n' in control_buffer:
                line, control_buffer = control_buffer.split(b'\n', 1)
                if not line.strip():
                    continue
                value = json.loads(line)
                if not isinstance(value, dict) or value.get('action') != 'cancel' or not value.get('reason'):
                    raise ValueError('Expected a cancellation request with a reason')
                request_cancel(value['reason'], 'controller-standard-input')
        except (OSError, ValueError, TypeError) as error:
            request_cancel(str(error), 'invalid-control-input')

    for signum in (signal.SIGINT, signal.SIGTERM):
        previous_handlers[signum] = signal.signal(signum, receive_signal)
    try:
        invocation = reserve_invocation(state, state_path, 'run:' + stage)
        invocation['permanent_wall_deadline_monotonic_ns'] = permanent_wall_alarm(state)
        preflight_limits(state, invocation['controller_cpu_reservation'], invocation['remaining_cpu_seconds_at_entry'])
        limits = state['limits']
        dependency_paths(state['installed_dependencies'])
        filesystem_envelope(workspace, limits['disk_bytes'], state['filesystem_envelope'])
        os.sched_setaffinity(0, state['affinity_cores'])
        remaining_cpu = limits['cpu_seconds'] - state['cpu_seconds_charged_upper_bound']
        elapsed = (time.monotonic_ns() - state['started_monotonic_ns']) / 10**9
        remaining_wall = limits['wall_seconds'] - elapsed
        if remaining_cpu < 2 or remaining_wall <= 3:
            raise RuntimeError('The permanent trial budget has no room for another stage')
        controller_reserve = invocation['controller_cpu_reservation']
        if not command or not isinstance(stage, str) or not stage or any(c not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_' for c in stage):
            raise ValueError('A stage needs a safe nonempty name and an entry point')
        if not math.isfinite(timeout_seconds) or timeout_seconds <= 0 or (worker_cpu_seconds is not None and worker_cpu_seconds < 1):
            raise ValueError('Worker time and CPU allowances must be finite and positive')
        allowance = min(timeout_seconds, remaining_wall - 2)
        requested_cpu = math.ceil(4 * allowance) if worker_cpu_seconds is None else worker_cpu_seconds
        worker_hard_cpu = min(requested_cpu, remaining_cpu - 1)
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
            if path.stat().st_dev != state['filesystem_envelope']['st_dev']:
                raise ValueError('Every worker output root must use the authenticated tmpfs')
        record = {'stage': stage, 'identifier': identifier, 'command': command,
            'utc_started': utc(), 'monotonic_started_ns': time.monotonic_ns(),
            'source_pins': state['source_pins'], 'write_roots': [str(path) for path in roots],
            'worker_wall_seconds': allowance, 'worker_RLIMIT_CPU_seconds': worker_hard_cpu,
            'controller_invocation_identifier': invocation['identifier'],
            'controller_cpu_reservation': controller_reserve,
            'total_cpu_reservation': worker_hard_cpu + 1,
            'reservation_scope': 'Worker CPU plus one second. Controller CPU is separately reserved in controller_invocations.',
            'status': 'reserved', 'accepted': False}
        state['cpu_seconds_charged_upper_bound'] += record['total_cpu_reservation']
        worker_reserved = True
        state['stages'].append(record)
        invocation['stage_identifier'] = identifier
        save(state_path, state)
        save(audit_dir / 'run_start.json', record)
        refusal = None
        if not unchanged(state['source_pins']):
            refusal = 'Frozen generic code changed before this stage'
        elif command[0] not in state['source_pins'] or not command[0].endswith('.py'):
            refusal = 'The requested Python entry point is not an exact frozen generic source'
        elif not unchanged(state['artifact_files']):
            refusal = 'A previously produced trial artifact changed'
        try:
            dependency_start = verify_dependencies(state['installed_dependencies'])
        except (ValueError, OSError) as error:
            refusal = 'Frozen installed dependencies failed verification: ' + str(error)
        existing = {str(path.resolve()) for root in roots for path in root.rglob('*') if path.is_file()}
        if existing.difference(state['artifact_files']):
            refusal = 'Unregistered files were placed in the output roots before the stage'
        if refusal:
            state['cpu_seconds_charged_upper_bound'] -= record['total_cpu_reservation']
            worker_reserved = False
            record.update(status='refused', refusal=refusal,
                worker_cpu_seconds=0, worker_cpu_seconds_charged_upper_bound=0)
            record['controller'] = finalize_invocation(state, state_path, invocation, 'refused', persist=False)
            save(audit_dir / 'run_receipt.json', record)
            save(state_path, state)
            return record
        import psutil
        ready_read, ready_write = os.pipe()
        gate_read, gate_write = os.pipe()
        before_children = cpu_children()
        temporary_root = roots[0] / 'runtime-temp'
        temporary_root.mkdir(exist_ok=True)
        if temporary_root.stat().st_dev != state['filesystem_envelope']['st_dev']:
            raise ValueError('The native temporary directory must use the authenticated tmpfs')
        environment = worker_environment(state, temporary_root)
        context = {**state, 'workspace': str(workspace), 'write_roots': [str(path) for path in roots],
                   'worker_wall_seconds': allowance, 'worker_environment': environment}
        save(audit_dir / 'worker_context.json', context)
        controller_pid = os.getpid()
        def restrict_worker():
            # No worker survives an unexpected controller failure or CPU signal.
            libc = ctypes.CDLL(None, use_errno=True)
            if libc.prctl(1, signal.SIGKILL, 0, 0, 0) != 0:
                os._exit(125)
            if os.getppid() != controller_pid:
                os._exit(125)
            signal.signal(signal.SIGINT, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_AS, (limits['worker_memory_bytes'], limits['worker_memory_bytes']))
            resource.setrlimit(resource.RLIMIT_CPU, (worker_hard_cpu, worker_hard_cpu))
            resource.setrlimit(resource.RLIMIT_FSIZE, (limits['disk_bytes'], limits['disk_bytes']))
            os.sched_setaffinity(0, state['affinity_cores'])
        maximum_rss, maximum_cpu, maximum_disk, violation, handshake = 0, 0, 0, None, None
        with (audit_dir / 'stdout.log').open('w') as log, (audit_dir / 'policy.jsonl').open('wb') as policy:
            worker_launch_attempted = True
            child = subprocess.Popen([sys.executable, '-I', '-S', '-B', str(Path(__file__).resolve()), '_worker',
                str(audit_dir / 'worker_context.json'), str(ready_write), str(gate_read), str(policy.fileno()), *command],
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, env=environment,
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
            elif cancellation is not None:
                child.kill()
            else:
                os.write(gate_write, b'G')
            os.close(gate_write)
            process = psutil.Process(child.pid)
            last_pin_check = 0
            while child.poll() is None:
                now = time.monotonic_ns()
                read_control()
                if cancellation is not None:
                    child.kill()
                    break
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
                if cpu_self() >= controller_reserve - min(15, max(2, controller_reserve // 3)):
                    violation = 'Controller CPU reserve reached; worker terminated before controller exhaustion'
                if rss > limits['aggregate_memory_bytes']:
                    violation = 'Aggregate RSS exceeded its hard address-space envelope'
                if maximum_disk > limits['disk_bytes']:
                    violation = 'Aggregate workspace disk budget exceeded'
                if now - state['started_monotonic_ns'] > limits['wall_seconds'] * 10**9 - 10**9:
                    violation = 'Permanent global wall deadline reached'
                if now - record['monotonic_started_ns'] > allowance * 10**9:
                    violation = 'Per-stage wall deadline reached'
                prior_cpu = state['cpu_seconds_charged_upper_bound'] - record['total_cpu_reservation'] - controller_reserve
                if prior_cpu + aggregate_cpu > limits['cpu_seconds'] - 1:
                    violation = 'Aggregate charged and active CPU budget reached'
                if now - last_pin_check > 2 * 10**9:
                    if not unchanged(state['source_pins']):
                        violation = 'Frozen generic source changed during execution'
                    last_pin_check = now
                if violation:
                    child.kill()
                    break
                time.sleep(0.5)
            exit_code = child.wait()
        actual_worker_cpu = cpu_children() - before_children
        filesystem_envelope(workspace, limits['disk_bytes'], state['filesystem_envelope'])
        source_ok = unchanged(state['source_pins'])
        prior_artifacts_ok = unchanged(state['artifact_files'])
        dependency_ok = True
        try:
            dependency_finish = verify_dependencies(state['installed_dependencies'])
        except (ValueError, OSError) as error:
            dependency_ok = False
            dependency_finish = {'error': type(error).__name__, 'reason': str(error)}
            violation = 'Frozen installed dependencies changed during execution'
        blocked = [json.loads(line) for line in (audit_dir / 'policy.jsonl').read_text().splitlines() if line]
        worker_charge = math.ceil(actual_worker_cpu)
        state['cpu_seconds_charged_upper_bound'] -= record['total_cpu_reservation']
        state['cpu_seconds_charged_upper_bound'] += worker_charge
        worker_reserved = False
        record.update(worker_cpu_seconds=actual_worker_cpu,
            worker_cpu_seconds_charged_upper_bound=worker_charge)
        final_disk_bytes = workspace_bytes(workspace)
        if final_disk_bytes > limits['disk_bytes']:
            violation = 'Aggregate workspace disk budget exceeded at the final checkpoint'
        accepted = exit_code == 0 and not violation and not blocked and source_ok and prior_artifacts_ok and dependency_ok and cancellation is None
        status = 'accepted' if accepted else ('blocked-input' if blocked else 'failed')
        if exit_code == 124 or (violation and 'deadline' in violation):
            status = 'timeout'
        if cancellation is not None:
            status = 'cancelled'
        produced = {str(path.resolve()): digest(path) for root in roots
                    for path in root.rglob('*') if path.is_file()}
        # Outputs of a failed computation remain available as explicitly
        # labelled partial artifacts, never as an accepted mathematical result.
        state['artifact_files'].update(produced)
        record.update(status=status, accepted=accepted, exit_code=exit_code,
            violation=violation, policy_blocks=blocked, source_files_unchanged=source_ok,
            cancellation=cancellation, installed_dependencies_unchanged=dependency_ok,
            dependencies_at_start=dependency_start, dependencies_at_finish=dependency_finish,
            prior_artifacts_unchanged=prior_artifacts_ok, worker_handshake=handshake,
            worker_cpu_seconds=actual_worker_cpu, worker_cpu_seconds_charged_upper_bound=worker_charge,
            wall_ns=time.monotonic_ns() - record['monotonic_started_ns'],
            maximum_observed_aggregate_RSS_bytes=maximum_rss,
            aggregate_RSS_peak_upper_bound_bytes=1024 * (
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss + resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
            aggregate_observed_CPU_high_water_seconds=maximum_cpu,
            aggregate_disk_high_water_bytes=max(maximum_disk, final_disk_bytes),
            output_sha256=produced)
        record['controller'] = finalize_invocation(state, state_path, invocation, status, accepted, persist=False)
        save(audit_dir / 'run_receipt.json', record)
        state['elapsed_wall_ns'] = time.monotonic_ns() - state['started_monotonic_ns']
        save(state_path, state)
        return record
    except Exception as error:
        # Ordinary refusals and caught controller failures keep the original
        # clock and CPU liability. No worker is released after this boundary.
        if child is not None:
            if child.poll() is None:
                child.kill()
            child.wait()
        if invocation is not None:
            if worker_reserved:
                state['cpu_seconds_charged_upper_bound'] -= record['total_cpu_reservation']
                # Popen itself reaps a failed preexec child before raising;
                # that CPU is charged even when no Popen object was assigned.
                measured = cpu_children() - before_children
                charged = math.ceil(measured)
                state['cpu_seconds_charged_upper_bound'] += charged
                record.update(worker_cpu_seconds=measured,
                    worker_cpu_seconds_charged_upper_bound=charged)
                worker_reserved = False
            failure = {'type': type(error).__name__, 'reason': str(error)}
            invocation['error'] = failure
            status = 'controller-failed' if worker_launch_attempted else 'refused'
            if record is not None:
                record.update(status=status, accepted=False, controller_exception=failure,
                    exit_code=child.returncode if child is not None else None,
                    violation='Controller exception after worker creation was attempted' if worker_launch_attempted else None)
            if invocation['status'] == 'reserved':
                controller = finalize_invocation(state, state_path, invocation, status, persist=False)
            else:
                invocation.update(status=status, accepted=False)
                controller = invocation['controller']
            if record is not None:
                record['controller'] = controller
                save(audit_dir / 'run_receipt.json', record)
            save(state_path, state)
        raise
    finally:
        if child is not None:
            if child.poll() is None:
                child.kill()
            child.wait()
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)
        lock.close()


def finish(workspace):
    workspace = Path(workspace).resolve()
    lock = take_lock(workspace)
    state_path = workspace / 'TRIAL.json'
    invocation = None
    try:
        state = json.loads(state_path.read_text())
        invocation = reserve_invocation(state, state_path, 'finish')
        invocation['permanent_wall_deadline_monotonic_ns'] = permanent_wall_alarm(state)
        preflight_limits(state, invocation['controller_cpu_reservation'], invocation['remaining_cpu_seconds_at_entry'])
        if invocation['remaining_cpu_seconds_at_entry'] < 3:
            raise RuntimeError('No conservative controller CPU allowance remains for finalization')
        os.sched_setaffinity(0, state['affinity_cores'])
        dependency_paths(state['installed_dependencies'])
        state['source_files_unchanged'] = unchanged(state['source_pins'])
        state['filesystem_envelope_unchanged'] = filesystem_envelope(workspace,
            state['limits']['disk_bytes'], state['filesystem_envelope']) == state['filesystem_envelope']
        state['installed_dependencies_unchanged'] = True
        try:
            state['dependency_final_review'] = verify_dependencies(state['installed_dependencies'])
        except (ValueError, OSError) as error:
            state['installed_dependencies_unchanged'] = False
            state['dependency_final_review'] = {'error': type(error).__name__, 'reason': str(error)}
        state['artifacts_unchanged'] = unchanged(state['artifact_files'])
        state['workspace_bytes'] = workspace_bytes(workspace)
        state['finish_controller'] = finalize_invocation(state, state_path, invocation, 'finished', persist=False)
        state['elapsed_wall_ns'] = time.monotonic_ns() - state['started_monotonic_ns']
        state['finished_utc'] = utc()
        state['resource_compliant'] = (state['elapsed_wall_ns'] <= state['limits']['wall_seconds'] * 10**9
            and state['cpu_seconds_charged_upper_bound'] <= state['limits']['cpu_seconds']
            and state['workspace_bytes'] <= state['limits']['disk_bytes']
            and state['source_files_unchanged'] and state['artifacts_unchanged'] and state['installed_dependencies_unchanged']
            and state['filesystem_envelope_unchanged']
            and all(stage['status'] != 'reserved' and not stage.get('violation') for stage in state['stages'])
            and all(item['status'] not in ('reserved', 'controller-failed') for item in state['controller_invocations']))
        invocation['accepted'] = state['resource_compliant']
        state['status'] = 'finished'
        save(state_path, state)
        return state
    except Exception as error:
        if invocation is not None:
            invocation['error'] = {'type': type(error).__name__, 'reason': str(error)}
            if invocation['status'] == 'reserved':
                finalize_invocation(state, state_path, invocation, 'refused')
            else:
                invocation.update(status='controller-failed', accepted=False)
                save(state_path, state)
        raise
    finally:
        lock.close()


if __name__ == '__main__':
    if not (sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode):
        raise RuntimeError('The controller and worker must be launched with python -I -S -B')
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
