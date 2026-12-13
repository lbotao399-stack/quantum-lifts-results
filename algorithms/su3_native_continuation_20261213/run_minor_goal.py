"""Run one registered complete-source native minor with durable attempt receipts."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import tempfile
import time

PACKAGE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    pending = path.with_suffix(path.suffix + ".writing")
    pending.write_text(json.dumps(value, indent=2) + "\n")
    pending.replace(path)


def checked_minor(value, height, width, prime):
    rank = value["rank"]
    if not 0 <= rank <= min(height, width) or not 0 < value["det"] < prime:
        raise ValueError("Invalid rank or determinant")
    for name, size in (("rows", height), ("columns", width)):
        entries = value[name]
        if len(entries) != rank or len(set(entries)) != rank or any(not 0 <= i < size for i in entries):
            raise ValueError("Invalid determinant indices")
    return rank


def run(repository, output, prime, length, calculation, weight):
    registration_path = PACKAGE / "MINOR_GOAL_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    if (prime not in registration["primes"] or list(weight) not in registration["weights"]
            or length not in registration["lengths"] or calculation not in registration["calculations"]):
        raise ValueError("Run falls outside the prospectively declared domain")
    root = repository / "algorithms/dual_singlets_20261118/taylor_hooks"
    for name, expected in registration["native_source_sha256"].items():
        if digest(root / name) != expected:
            raise ValueError(f"Native source changed: {name}")
    for name, expected in registration["new_source_sha256"].items():
        if digest(PACKAGE / name) != expected:
            raise ValueError(f"Registered source changed: {name}")
    output.mkdir(parents=True, exist_ok=True)
    tag = "-".join(map(str, weight)) + f"/{length}/{calculation}"
    seed = int.from_bytes(hashlib.sha256(f"stream-cartan/3/{prime}/{tag}".encode()).digest()[:4], "big") + 1
    native_args = ["SU3", *weight[2:], *weight[:2], length, prime, seed, calculation]
    minor_goal = registration["minor_goals"].get("-".join(map(str, weight)) + "/" + str(length), 0)
    number = len(list(output.glob("attempt-*.json"))) + 1
    prefix = output / f"attempt-{number:03d}"
    receipt_path = prefix.with_suffix(".json")
    stdout = prefix.with_suffix(".stdout.part")
    stderr = prefix.with_suffix(".stderr.txt")
    budget = registration["resources"]
    record = dict(registration_sha256=digest(registration_path),
                  start_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  native_arguments=native_args, status="preparing", stdout=stdout.name,
                  stderr=stderr.name, driver_sha256=digest(Path(__file__)))
    write(receipt_path, record)
    with tempfile.TemporaryDirectory(prefix="su3-stream-cartan-") as build:
        binary = Path(build) / "streamed_cartan"
        subprocess.run(["c++", "-std=c++17", "-O3", "-I", str(root / "native"), "-I", str(root),
                        str(PACKAGE / "streamed_cartan_minor_goal.cpp"), "-o", str(binary)], check=True)
        record.update(binary_sha256=digest(binary), status="running")
        write(receipt_path, record)
        def limits():
            resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],) * 2)
            resource.setrlimit(resource.RLIMIT_CPU, (budget["cpu_seconds"], budget["cpu_seconds"] + 1))
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        started = time.monotonic_ns()
        expired = False
        with stdout.open("wb") as out, stderr.open("wb") as err:
            child = subprocess.Popen([str(binary), *map(str, native_args)], stdout=out, stderr=err,
                                     env={**os.environ, "PAR_THREADS": "1", "SU3_NATIVE_CHECKPOINT_PATH": str(prefix.with_suffix(".checkpoint.json")), "SU3_NATIVE_MINOR_GOAL": str(minor_goal)},
                                     preexec_fn=limits, start_new_session=True)
            try:
                status = child.wait(timeout=budget["elapsed_seconds"])
            except subprocess.TimeoutExpired:
                expired = True
                os.killpg(child.pid, signal.SIGTERM)
                try:
                    status = child.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGKILL)
                    status = child.wait()
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        record.update(exit_code=status, elapsed_ns=time.monotonic_ns()-started,
                      user_cpu_seconds=after.ru_utime-before.ru_utime,
                      system_cpu_seconds=after.ru_stime-before.ru_stime,
                      cumulative_peak_rss_kib=after.ru_maxrss,
                      stdout_sha256=digest(stdout), stderr_sha256=digest(stderr),
                      status="timeout" if expired else "native_failed" if status else "native_completed")
        write(receipt_path, record)
        checkpoint_path = prefix.with_suffix(".checkpoint.json")
        if checkpoint_path.exists():
            checkpoint = json.loads(checkpoint_path.read_bytes())
            if (checkpoint["prime"] != prime or checkpoint["seed"] != seed
                    or checkpoint["length"] != length or checkpoint["sector"] != list(weight[2:]+weight[:2])):
                raise ValueError("Checkpoint has a different domain")
            lower = checked_minor(checkpoint["minor"], checkpoint["evaluated_rows"], checkpoint["cochains"], prime)
            record.update(checkpoint=checkpoint_path.name, checkpoint_sha256=digest(checkpoint_path),
                          checkpoint_stage=checkpoint["stage"], checkpoint_rank_lower_bound=lower)
            write(receipt_path, record)
        if status or expired:
            print(json.dumps(record), flush=True)
            return 1
        result = json.loads(stdout.read_bytes())
        if (result["mode"] != "streamed_native_Cartan_minor" or result["calculation"] != calculation
                or result["gauge"] != "SU3" or result["sector"] != list(weight[2:]+weight[:2])
                or result["prime"] != prime or result["seed"] != seed or result["length"] != length
                or result["j"] != 2*sum(weight)+sum(weight[:2]) or result["minor_goal"] != minor_goal):
            raise ValueError("Native result has a different domain")
        rank = checked_minor(result["outgoing"], result["outgoing_rows"], result["cochains"], prime)
        summary = dict(weight=weight, length=length, prime=prime, cochains=result["cochains"],
                       target_cochains=result["target_cochains"], outgoing_lower_bound=rank,
                       classical_functional_sweep_complete=result["classical_functional_sweep_complete"],
                       minor_goal=minor_goal)
        if calculation == "joint":
            joint = checked_minor(result["outgoing_and_Cartan"], result["joint_rows"], result["cochains"], prime)
            if joint < rank:
                raise ValueError("The stacked matrix has a smaller witnessed rank")
            summary["joint_lower_bound"] = joint
        final = prefix.with_suffix(".stdout.json")
        stdout.replace(final)
        record.update(stdout=final.name, status="validated_minor", result=summary)
        write(receipt_path, record)
        print(json.dumps(summary), flush=True)
        return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--prime", type=int, required=True)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--calculation", choices=("edge", "joint"), required=True)
    parser.add_argument("--weight", nargs=5, type=int, required=True)
    args = parser.parse_args()
    raise SystemExit(run(args.repository.resolve(), args.output, args.prime, args.length,
                         args.calculation, tuple(args.weight)))
