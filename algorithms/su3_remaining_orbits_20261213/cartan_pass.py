"""Checkpoint the complete native Cartan-kernel test at one rotation weight.

The input is the unchanged public native checkout identified in the registration.
Every native result, timeout and failed attempt is retained.  An incomplete pass
does not certify a module.  The script constructs no cochain projector.
"""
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


def seed(prime, weight, length):
    member = "-".join(map(str, weight)) + f"/{length}.json"
    return int.from_bytes(hashlib.sha256(f"3/{prime}/{member}".encode()).digest()[:4], "big") + 1


def minor(record, rows, columns, prime):
    rank = record["rank"]
    for key, count in (("rows", rows), ("columns", columns)):
        indices = record[key]
        assert len(indices) == rank == len(set(indices))
        assert all(0 <= i < count for i in indices)
    assert 0 < record["det"] < prime
    assert rank or record["det"] == 1
    return rank


def validate(result, registration, prime, length):
    weight = registration["weight_dotted_first"]
    dims = {int(k): v for k, v in registration["complete_cochain_dimensions"].items()}
    assert result["mode"] == "classical_Cartan_kernel"
    assert result["gauge"] == "SU3"
    assert result["sector"] == weight[2:] + weight[:2]
    assert result["j"] == 2 * sum(weight) + sum(weight[:2])
    assert result["prime"] == prime and result["seed"] == seed(prime, weight, length)
    assert result["length"] == length and result["cochains"] == dims[length]
    incoming = outgoing = joint = 0
    if dims[length]:
        assert result["parent"] == dims.get(length - 1, 0)
        assert result["next"] == dims.get(length + 1, 0)
        incoming = minor(result["incoming"], dims[length], result["parent"], prime)
        outgoing = minor(result["outgoing"], result["next"], dims[length], prime)
        joint = minor(result["outgoing_and_Cartan"], result["stacked_rows"], dims[length], prime)
    assert joint >= outgoing and incoming + joint <= dims[length]
    return dict(length=length, cochains=dims[length], incoming=incoming,
                outgoing=outgoing, joint=joint,
                classical_upper=dims[length] - incoming - outgoing,
                Cartan_kernel_upper=dims[length] - incoming - joint)


def run(repository, output, prime, requested_lengths=None):
    registration_path = PACKAGE / "CARTAN_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    assert prime in registration["primes"]
    root = repository / "algorithms/dual_singlets_20261118/taylor_hooks"
    for key, expected in registration["native_source_sha256"].items():
        if digest(root / key) != expected:
            raise ValueError(f"Native input differs: {key}")
    lengths = registration["length_order"] if requested_lengths is None else requested_lengths
    assert len(lengths) == len(set(lengths)) and set(lengths) <= set(registration["length_order"])
    output.mkdir(parents=True, exist_ok=True)
    receipt_path = output / "receipt.json"
    if receipt_path.exists():
        receipt = json.loads(receipt_path.read_bytes())
        assert receipt["registration_sha256"] == digest(registration_path)
        assert receipt["driver_sha256"] == digest(Path(__file__)) and receipt["prime"] == prime
    else:
        receipt = dict(registration_sha256=digest(registration_path),
                       driver_sha256=digest(Path(__file__)), prime=prime,
                       attempts=[], completed=[], whole_pass_completed=False)
    completed = {r["length"] for r in receipt["completed"]}
    budget = registration["resources"]
    clock = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="su3-wide-cartan-") as build:
        binary = Path(build) / "cartan_kernel"
        subprocess.run(["c++", "-O3", "-std=c++17", "-I", str(root / "native"),
                        str(root / "su2_cartan_kernel.cpp"), "-o", str(binary)], check=True)
        for length in lengths:
            if length in completed:
                continue
            elapsed_remaining = budget["whole_pass_elapsed_seconds"] - (time.monotonic() - clock)
            if elapsed_remaining <= 0:
                break
            attempt = len(receipt["attempts"]) + 1
            tag = f"attempt-{attempt:03d}-length-{length}"
            stdout = output / (tag + ".stdout.part")
            stderr = output / (tag + ".stderr.txt")
            weight = registration["weight_dotted_first"]
            argv = [*weight[2:], *weight[:2], length, prime, seed(prime, weight, length), "SU3"]
            def limits():
                resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],) * 2)
                resource.setrlimit(resource.RLIMIT_CPU, (budget["per_length_cpu_seconds"],
                                                        budget["per_length_cpu_seconds"] + 1))
            usage0 = resource.getrusage(resource.RUSAGE_CHILDREN)
            begin = time.monotonic_ns()
            row = dict(attempt=attempt, length=length, native_argv=argv,
                       start_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                       status="running", stdout=stdout.name, stderr=stderr.name)
            receipt["attempts"].append(row)
            write(receipt_path, receipt)
            timeout = False
            with stdout.open("wb") as out, stderr.open("wb") as err:
                child = subprocess.Popen([str(binary), *map(str, argv)], stdout=out, stderr=err,
                                         env={**os.environ, "PAR_THREADS": "1"},
                                         preexec_fn=limits, start_new_session=True)
                try:
                    exit_code = child.wait(timeout=min(budget["per_length_elapsed_seconds"], elapsed_remaining))
                except subprocess.TimeoutExpired:
                    timeout = True
                    os.killpg(child.pid, signal.SIGTERM)
                    try:
                        exit_code = child.wait(timeout=10)
                    except subprocess.TimeoutExpired:
                        os.killpg(child.pid, signal.SIGKILL)
                        exit_code = child.wait()
            usage1 = resource.getrusage(resource.RUSAGE_CHILDREN)
            row.update(elapsed_ns=time.monotonic_ns() - begin,
                       user_cpu_seconds=usage1.ru_utime - usage0.ru_utime,
                       system_cpu_seconds=usage1.ru_stime - usage0.ru_stime,
                       cumulative_peak_rss_kib=usage1.ru_maxrss,
                       exit_code=exit_code, stdout_sha256=digest(stdout), stderr_sha256=digest(stderr),
                       status="timeout" if timeout else "native_failed" if exit_code else "native_completed")
            if exit_code == 0 and not timeout:
                result = json.loads(stdout.read_bytes())
                bound = validate(result, registration, prime, length)
                final = stdout.with_suffix(".json")
                stdout.replace(final)
                row["stdout"] = final.name
                row["status"] = "validated"
                receipt["completed"].append(bound)
                completed.add(length)
                print(json.dumps(bound), flush=True)
            else:
                print(json.dumps({k: row[k] for k in ("length", "status", "exit_code", "elapsed_ns")}), flush=True)
            receipt["completed"].sort(key=lambda r: r["length"])
            receipt["whole_pass_completed"] = completed == set(registration["length_order"])
            write(receipt_path, receipt)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--prime", type=int, choices=(1000003, 1000033), required=True)
    parser.add_argument("--lengths", nargs="+", type=int)
    args = parser.parse_args()
    run(args.repository.resolve(), args.output, args.prime, args.lengths)
