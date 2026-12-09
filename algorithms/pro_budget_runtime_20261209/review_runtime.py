"""Check the inherited resource filter on synthetic, task-independent controls."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[2]
RUNTIME = ROOT / "algorithms/discovery_identity_20261205/trial_runtime.py"

PROGRAM = r'''
import errno,json,os,resource,sys,threading
sys.path.insert(0,sys.argv[1])
import trial_runtime
cores=sorted(os.sched_getaffinity(0))[:4]
os.sched_setaffinity(0,cores)
resource.setrlimit(resource.RLIMIT_CPU,(10,10))
resource.setrlimit(resource.RLIMIT_AS,(512*2**20,512*2**20))
isolation=trial_runtime.install_process_filter()
results={}
for name,operation in [
    ("fork",os.fork),
    ("execute",lambda:os.execv("/bin/true",["true"])),
    ("change_cpu_limit",lambda:resource.setrlimit(resource.RLIMIT_CPU,(5,5))),
    ("change_affinity",lambda:os.sched_setaffinity(0,cores[:1])),
]:
    try:
        value=operation()
    except (OSError,ValueError) as error:
        # CPython maps EPERM from setrlimit to ValueError, including when a
        # seccomp filter forbids a valid request to lower the existing cap.
        denied=(isinstance(error,OSError) and error.errno==errno.EPERM) or (
            name=="change_cpu_limit" and isinstance(error,ValueError)
            and resource.getrlimit(resource.RLIMIT_CPU)==(10,10))
        results[name]={"denied":denied,"exception":type(error).__name__,
                       "errno":getattr(error,"errno",None)}
    else:
        if name=="fork":
            if value==0:os._exit(91)
            os.waitpid(value,0)
        results[name]={"denied":False}
assert all(row["denied"] for row in results.values()),results
thread_result=[]
worker=threading.Thread(target=lambda:thread_result.append(sum(range(17))))
worker.start()
worker.join()
assert thread_result==[136]
assert sorted(os.sched_getaffinity(0))==cores
assert resource.getrlimit(resource.RLIMIT_CPU)==(10,10)
assert resource.getrlimit(resource.RLIMIT_AS)==(512*2**20,512*2**20)
blocks=[]
try:
    for _ in range(17):blocks.append(bytearray(32*2**20))
except MemoryError:
    allocation={"limited":True,"allocated_blocks":len(blocks),"block_bytes":32*2**20}
else:
    allocation={"limited":False}
assert allocation["limited"]
blocks.clear()
print(json.dumps({"isolation":isolation,"denials":results,"thread_sum":thread_result[0],
    "affinity":cores,"hard_cpu_seconds":10,"hard_address_space_bytes":512*2**20,
    "allocation_control":allocation,"passed":True}),flush=True)
'''


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    raw = RUNTIME.read_bytes()
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                       MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    result = subprocess.run([sys.executable, "-B", "-c", PROGRAM, str(RUNTIME.parent)],
                            text=True, capture_output=True, timeout=20, env=environment)
    checked = json.loads(result.stdout) if result.returncode == 0 else None
    receipt = {
        "schema": "generic-resource-filter-environment-review-v1",
        "scientific_task_disclosed": False,
        "scientific_points": 0,
        "runtime_source_sha256": hashlib.sha256(raw).hexdigest(),
        "review_source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "python": sys.version,
        "returncode": result.returncode,
        "stderr": result.stderr,
        "checks": checked,
        "passed": result.returncode == 0 and checked is not None and checked["passed"],
        "scope": "Actual kernel denials and hard limits on synthetic controls; no discovery computation.",
        "disk_limit_caveat": "The inherited 50-ms workspace observer and per-file size limit do not alone prove a strict aggregate disk peak. A trial also needs a bound on transient artifacts.",
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": receipt["passed"], "returncode": result.returncode}))
    if not receipt["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
