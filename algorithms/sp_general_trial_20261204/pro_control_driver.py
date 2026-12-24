"""Synthetic resource controls only.  Contains no gauge group calculation."""
from __future__ import annotations

import ctypes
import errno
import gc
import json
import os
from pathlib import Path
import resource
import socket
import threading
import time


def denied(action):
    try:
        action()
    except (OSError, RuntimeError, ValueError) as error:
        if isinstance(error, OSError):
            assert error.errno in (errno.EPERM, errno.EACCES, errno.EROFS, errno.ENOENT), error
        return {"denied": True, "type": type(error).__name__, "message": str(error)}
    raise AssertionError("A forbidden operation unexpectedly succeeded")


def run(task, workdir):
    workdir.mkdir()
    case = task["synthetic_case"]
    result = {"synthetic_case": case, "target_calculations": 0}
    if case == "capabilities":
        result["fork"] = denied(os.fork)
        result["thread"] = denied(lambda: threading.Thread(target=lambda: None).start())
        result["socket"] = denied(lambda: socket.socket(socket.AF_INET, socket.SOCK_STREAM))
        result["affinity"] = denied(lambda: os.sched_setaffinity(0, os.sched_getaffinity(0)))
        result["limits"] = denied(lambda: resource.setrlimit(resource.RLIMIT_AS, (1 << 40, 1 << 40)))
        result["readonly_engine"] = denied(lambda: (Path("/engine") / "forbidden").write_text("x"))
        result["outside_filesystem"] = denied(lambda: Path("/workspace").iterdir().__next__())
        libc = ctypes.CDLL(None, use_errno=True)
        assert libc.unshare(0x10000000) == -1 and ctypes.get_errno() == errno.EPERM
        result["unshare"] = {"denied": True}
        (workdir / "allowed.txt").write_text("only the bounded workspace is writable\n")
    elif case == "memory":
        allocations = []
        try:
            while True:
                allocations.append(bytearray(8 * 1024 * 1024))
        except MemoryError:
            result["memory_limit_enforced"] = True
            result["retained_bytes_before_failure"] = len(allocations) * 8 * 1024 * 1024
        del allocations
        gc.collect()
    elif case == "disk":
        count = 0
        try:
            while True:
                (workdir / f"data-{count:06d}").write_bytes(b"x" * (1024 * 1024))
                count += 1
        except OSError as error:
            assert error.errno == errno.ENOSPC, error
            result["aggregate_tmpfs_limit_enforced"] = True
            result["complete_MiB_files_before_failure"] = count
            stats = os.statvfs("/work")
            result["total_blocks_bytes"] = stats.f_blocks * stats.f_frsize
            result["allocated_bytes_at_failure"] = (stats.f_blocks - stats.f_bfree) * stats.f_frsize
        for path in workdir.iterdir():
            path.unlink()
    elif case == "CPU":
        value = 0
        while True:
            value += 1
    elif case == "wall":
        time.sleep(60)
        raise AssertionError("The wall deadline failed")
    elif case == "dependencies":
        import flint
        import numpy as np
        import scipy
        import sympy
        assert flint.fmpz_mat([[1, 2], [3, 5]]).det() == -1
        assert np.array([[1, 2], [3, 5]], dtype=np.int64).sum() == 11
        result["imports"] = {x.__name__: {"version": x.__version__, "file": x.__file__}
                             for x in (flint, np, scipy, sympy)}
        assert next(line for line in Path("/proc/self/status").read_text().splitlines()
                    if line.startswith("Threads:")).split()[1] == "1"
    elif case == "unknown":
        return {"scientific_status": "unknown", "decisive_check_passed": False,
                "outcome": "intentional_synthetic_failure", "target_calculations": 0}
    elif case == "post_auth_failure":
        # The input deliberately pins only the interpreter, so the result is
        # complete here but the mandatory post-import audit must reject it.
        result["intentional_post_authentication_failure"] = True
    else:
        raise AssertionError("Unknown synthetic control")
    (workdir / "control.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    return {"scientific_status": "complete", "decisive_check_passed": True,
            "outcome": "synthetic_resource_control_only", "target_calculations": 0,
            "control": result}
