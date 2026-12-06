"""Run independent native F4 reconstruction passes against finished integral tables and record their costs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from replay_fibre import DATA, HERE, record, steps


def review(task, work):
    label, args = task
    component = int(args[args.index("--component")+1])
    directory = work / "parallel-reviews" / label
    directory.mkdir(parents=True, exist_ok=True)
    shared = args[-1]
    private = directory / shared.name
    script = HERE / args[0]
    kind = args[args.index("--kind")+1] if "--kind" in args else script.stem.rsplit("_",1)[1]
    family = args[args.index("--family")+1] if "--family" in args else "middle"
    reference = DATA / ("integral" if component else "rational") / "native-review.json"
    reports = json.loads(reference.read_bytes())["receipts"]
    expected = reports["middle"][kind] if family == "middle" else reports["predecessors"][family][kind]
    command = [sys.executable,"-B",str(script),*map(str,args[1:-1]),str(private)]
    cost = directory/"cost.json"
    with (directory/"lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if cost.is_file():
            previous = json.loads(cost.read_bytes())
            if previous["exit"] or previous["command"] != command or json.loads(private.read_bytes()) != expected:
                raise ArithmeticError("Previous measured review differs from its certificate")
        elif shared.is_file():
            return
        else:
            # Each attempt is measured, including a resumed private checkpoint.
            env = dict(os.environ,OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1")
            before = time.monotonic()
            with (directory/"output.log").open("ab") as log:
                process = subprocess.Popen(command,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
                _, status, usage = os.wait4(process.pid,0)
                process.returncode = os.waitstatus_to_exitcode(status)
            result = {"stage":label,"script_sha256":sha256(script.read_bytes()).hexdigest(),"command":command,
                      "exit":process.returncode,"elapsed_seconds":time.monotonic()-before,
                      "user_seconds":usage.ru_utime,"system_seconds":usage.ru_stime,
                      "peak_rss_bytes":usage.ru_maxrss*(1 if sys.platform=="darwin" else 1024)}
            if process.returncode:
                record(directory/f"failure-{time.time_ns()}.json",result)
                raise RuntimeError(f"Failed review {label}")
            if json.loads(private.read_bytes()) != expected:
                record(directory/f"mismatch-{time.time_ns()}.json",result)
                raise ArithmeticError(f"Native review {label} differs from the certified data")
            result["certificate_sha256"] = sha256(private.read_bytes()).hexdigest()
            record(cost,result)
        try:
            os.link(private,shared)
        except FileExistsError:
            pass  # A running serial pass owns its checkpoint and its full cost.
        print(label,flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose a positive number of workers")
    work = args.work.resolve()
    # These checks have no dependencies on one another. Starting at the opposite
    # end of the serial list keeps the two processes on different families.
    tasks = [(label,cmd) for label,cmd in steps(work) if label.startswith(("review-0-","review-1-"))]
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(lambda task: review(task,work),reversed(tasks)))
