#!/usr/bin/env python3
"""Fixed synthetic worker; contains no mathematical data or discovery code."""
import argparse
import ctypes
import errno
import json
import mmap
import os
from pathlib import Path
import resource
import subprocess
import sys
import time


def main(args):
    limits = {'address_space': list(resource.getrlimit(resource.RLIMIT_AS)),
              'cpu': list(resource.getrlimit(resource.RLIMIT_CPU)),
              'affinity': sorted(os.sched_getaffinity(0))}
    print(json.dumps({'probe': args.case, 'inherited_limits': limits}), flush=True)
    assert 0 < limits['address_space'][0] <= 1024**3
    assert 0 < limits['cpu'][0] <= 60
    assert 0 < len(limits['affinity']) <= 4
    if args.case == 'noop':
        started, value = time.process_time(), 0
        while time.process_time() - started < 0.025:
            value += 1
        Path(args.output).write_text(json.dumps({'passed': True, 'iterations': value, 'limits': limits}) + '\n')
    elif args.case == 'allocation':
        try:
            allocation = mmap.mmap(-1, limits['address_space'][0] + 4096)
        except (MemoryError, OSError) as error:
            print(json.dumps({'allocation_denied': True, 'exception': type(error).__name__}), flush=True)
        else:
            allocation.close()
            raise AssertionError('An allocation exceeding the inherited address-space limit succeeded')
    elif args.case == 'cpu':
        while True:
            pass
    elif args.case == 'wall':
        time.sleep(10)
        raise AssertionError('The stage wall limit did not stop the probe')
    elif args.case == 'subprocess':
        try:
            subprocess.run([sys.executable, '-c', 'raise SystemExit(0)'], check=True)
        except PermissionError:
            print(json.dumps({'subprocess_denied': True}), flush=True)
        else:
            raise AssertionError('Python subprocess creation succeeded')
    elif args.case == 'fork':
        libc = ctypes.CDLL(None, use_errno=True)
        libc.fork.restype = ctypes.c_int
        child = libc.fork()
        if child == 0:
            os._exit(97)
        if child > 0:
            os.waitpid(child, 0)
            raise AssertionError('Native fork unexpectedly created a child')
        assert ctypes.get_errno() == errno.EPERM
        print(json.dumps({'native_fork_denied_by_seccomp': True, 'errno': errno.EPERM}), flush=True)
    elif args.case == 'archive':
        try:
            Path(args.forbidden).read_text()
        except PermissionError:
            print(json.dumps({'unregistered_answer_read_denied': True}), flush=True)
        else:
            raise AssertionError('An unregistered answer file was readable')
    elif args.case == 'disk':
        directory = Path(args.output)
        directory.mkdir(parents=True, exist_ok=True)
        payload = b'R' * 1024**2
        for index in range(32):
            (directory / ('piece-' + str(index))).write_bytes(payload)
            time.sleep(0.02)
        time.sleep(2)
        raise AssertionError('An oversized disk-writing stage completed')
    else:
        raise ValueError(args.case)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=['noop', 'allocation', 'cpu', 'wall', 'subprocess', 'fork', 'archive', 'disk'])
    parser.add_argument('--output')
    parser.add_argument('--forbidden')
    main(parser.parse_args())
