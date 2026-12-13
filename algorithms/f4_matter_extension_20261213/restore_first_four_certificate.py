"""Authenticate the complete four-type archive and optionally expand a full input.

Expansion uses only archived sources and archived exact data. Every
coefficient dictionary is reconstructed and compared before expansion.
Large candidate/transfer files are rebuilt and checked against their
original uncompressed hashes. No absent payload is treated as present.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import resource
import shutil
import subprocess
import tarfile
from time import monotonic, monotonic_ns, process_time_ns


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--expand", choices=("0006", "0008", "0015", "0024"))
    parser.add_argument("--elapsed-seconds", type=int, default=900)
    args = parser.parse_args()
    assert args.elapsed_seconds > 0
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    assert not any(work.iterdir()), "use an empty restoration directory"
    started, cpu = monotonic_ns(), process_time_ns()
    deadline = monotonic() + args.elapsed_seconds
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (12 << 30, 12 << 30))
    resource.setrlimit(resource.RLIMIT_FSIZE, (2 << 30, 2 << 30))
    packet = work / "packet"
    with tarfile.open(args.archive, "r:gz") as archive:
        members = archive.getmembers()
        names = [item.name for item in members]
        assert len(names) == len(set(names))
        assert all(item.isfile() and not PurePosixPath(item.name).is_absolute() and
                   ".." not in PurePosixPath(item.name).parts for item in members)
        manifest = json.loads(archive.extractfile("MANIFEST.json").read())
        assert set(names) == set(manifest["bundled_files"]) | {"MANIFEST.json"}
        for item in members:
            data = archive.extractfile(item).read()
            if item.name != "MANIFEST.json":
                record = manifest["bundled_files"][item.name]
                assert len(data) == record["bytes"] and sha256(data).hexdigest() == record["sha256"]
            output = packet / item.name
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes(data)
    assert manifest["total_scalar_copies"] == 122
    result = dict(archive_sha256=digest(args.archive), every_bundled_file_authenticated=True,
                  archived_files=len(names), full_spectator_types=53, full_spectator_copies=202,
                  complete_scalar_copies=122, native_expansion=None, resources=[], score_credit=0)

    def run(stage, command, cwd):
        remaining = deadline-monotonic()
        assert remaining > 0, "restoration elapsed cap"
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        begin = monotonic_ns()
        with (work / (stage + ".stdout")).open("wb") as stdout, (work / (stage + ".stderr")).open("wb") as stderr:
            process = subprocess.run(list(map(str, command)), cwd=cwd, stdout=stdout, stderr=stderr,
                                     timeout=remaining, check=False)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        record = dict(stage=stage, exit_code=process.returncode, elapsed_nanoseconds=monotonic_ns()-begin,
                      reported_user_seconds=str(after.ru_utime-before.ru_utime),
                      reported_system_seconds=str(after.ru_stime-before.ru_stime),
                      children_peak_resident_kib=after.ru_maxrss)
        result["resources"].append(record)
        print(json.dumps(record), flush=True)
        assert process.returncode == 0

    if args.expand:
        package = packet / "sources/algorithms/f4_matter_extension_20261213"
        native = work / "native"
        native.mkdir()
        for name in ("colour.dat", "extra.dat"):
            shutil.copyfile(packet / "native" / name, native / name)
        for name in ("export_spectator_certificate", "ten_type_scalar", "ten_type_factored"):
            run("compile-" + name, ["c++", "-std=c++17", "-O2", package / (name + ".cpp"),
                                    "-lgmpxx", "-lgmp", "-o", work / name], native)
        dictionaries = work / "rebuilt-coefficients"
        run("rebuild-all-coefficient-dictionaries", [work / "export_spectator_certificate", packet / "inputs", dictionaries], native)
        for name in ("complete-spectator-basis.txt", "exterior-extremals.txt") + tuple("highest-seeds-" + label + ".txt" for label in manifest["complete_input_types"]):
            assert (dictionaries / name).read_bytes() == (packet / "coefficients" / name).read_bytes(), name
        label = args.expand
        output = work / "expanded" / label
        output.mkdir(parents=True)
        for path in (packet / "inputs" / label).iterdir():
            shutil.copyfile(path, output / path.name)
        arguments = [*map(int, label), manifest["scalar_copies"][label], output]
        run("generate-" + label, [work / "ten_type_scalar", "generate", *arguments], native)
        assert (output / "plans.txt").read_bytes() == (packet / "inputs" / label / "plans.txt").read_bytes()
        precursors = manifest["reproducible_precursors_not_bundled"][label]
        for name, record in precursors.items():
            path = output / name
            assert path.stat().st_size == record["uncompressed_bytes"] and digest(path) == record["uncompressed_sha256"], name
        run("assemble-" + label, [work / "ten_type_scalar", "assemble", *arguments], native)
        scalar = manifest["original_expanded_outputs_not_bundled"][label]["scalar.txt"]
        assert (output / "scalar.txt").stat().st_size == scalar["bytes"] and digest(output / "scalar.txt") == scalar["sha256"]
        run("factor-" + label, [work / "ten_type_factored", "factor", *arguments], native)
        assert (output / "marked-factored.txt").read_bytes() == (packet / "inputs" / label / "marked-factored.txt").read_bytes()
        run("reconstruct-" + label, [work / "ten_type_factored", "reconstruct", *arguments], native)
        expected_marked = manifest["original_expanded_outputs_not_bundled"][label].get("marked.txt")
        if expected_marked:
            assert (output / "marked-reconstructed.txt").stat().st_size == expected_marked["bytes"]
            assert digest(output / "marked-reconstructed.txt") == expected_marked["sha256"]
        result["native_expansion"] = dict(input_type=label, scalar_copies=manifest["scalar_copies"][label],
                                          all_six_exact_dictionaries_equal=True,
                                          all_original_precursor_files_equal=True, precursor_files=len(precursors),
                                          full_scalar_bytes_equal=True, full_factored_bytes_equal=True,
                                          full_marked_bytes_equal=bool(expected_marked),
                                          scalar_sha256=digest(output / "scalar.txt"),
                                          marked_sha256=digest(output / "marked-reconstructed.txt"))
    result.update(passed=True, elapsed_nanoseconds=monotonic_ns()-started, cpu_nanoseconds=process_time_ns()-cpu,
                  peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  elapsed_ceiling_seconds=args.elapsed_seconds, resource_scope="one core,12GiB address space,2GiB single file")
    (work / "restoration-receipt.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ("passed", "archive_sha256", "native_expansion")}), flush=True)


if __name__ == "__main__":
    main()
