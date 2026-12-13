"""Freeze complete compact tensors and original receipts for four scalar inputs.

The coefficient dictionaries, kernels and marked factors are payloads.
Large reproducible candidate/transfer files are explicitly excluded and
their exact reconstruction hashes are recorded separately.
"""
import argparse
from datetime import datetime, timezone
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import resource
import tarfile
from time import monotonic_ns, process_time_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LABELS = ("0006", "0008", "0015", "0024")
COPIES = {"0006": 37, "0008": 2, "0015": 44, "0024": 39}


def digest(data):
    return sha256(data).hexdigest()


def file_digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE / "data/first-four-complete-certificate.tar.gz")
    parser.add_argument("--receipt", type=Path, default=HERE / "first-four-certificate.json")
    args = parser.parse_args()
    assert not args.output.exists() and not args.receipt.exists(), "frozen outputs already exist"
    started, cpu = monotonic_ns(), process_time_ns()
    work = args.work.resolve()
    payload = {}

    def add(name, path):
        assert name not in payload and path.is_file(), (name, str(path))
        payload[name] = path.read_bytes()

    dictionary = work / "first-four-certificate"
    for path in sorted(dictionary.glob("*.txt")):
        add("coefficients/" + path.name, path)
    assert len(payload) == 6
    for label in LABELS:
        for name in ("plans.txt", "kernel.txt", "kernel-receipt.json", "selected.txt", "selection.txt", "marked-factored.txt"):
            add(f"inputs/{label}/{name}", work / label / name)
    for name in ("colour.dat", "extra.dat"):
        add("native/" + name, work / name)

    closeout_path = HERE / "ten-type-original-budget-closeout.json"
    closeout = json.loads(closeout_path.read_bytes())
    assert not closeout["original_campaign_complete"]
    assert closeout["complete_types"] == list(LABELS)
    for name, record in closeout["receipts_and_logs"].items():
        path = work / name
        assert path.stat().st_size == record["bytes"] and file_digest(path) == record["sha256"], name
        add("original-logs/" + name, path)
    for name in ("certificate-compile.stdout", "certificate-compile.stderr", "certificate-export.stdout", "certificate-export.stderr", "certificate-export-resources.json"):
        add("export-logs/" + name, work / name)

    local_sources = [
        "scalar_pilot.cpp", "ten_type_scalar.cpp", "ten_type_factored.cpp", "ten_type_transfer_check.cpp",
        "ten_type_kernel.py", "ten_type_resume.py", "ten_type_spectator_run.py", "ten_type_mark_bounded.cpp",
        "export_spectator_certificate.cpp", "restore_first_four_certificate.py",
        "first_four_certificate.py", "scalar_pilot_review.py", "ten_type_native.py",
        "ten_type_compact_review.py", "review_transfer_preimages.cpp",
        "TEN_TYPE_COMPACT_REVIEW_REGISTRATION.json", "TEN_TYPE_REGISTRATION.json",
        "TEN_TYPE_RESUME_REGISTRATION.json", "TEN_TYPE_SPECTATOR_REGISTRATION.json",
        "TEN_TYPE_SPECTATOR_PROOF.md", "TEN_TYPE_GHOST.md", "FIRST_FOUR_CERTIFICATE.md",
        "ten-type-original-budget-closeout.json", "ten-type-factored-controls.json",
        "ten-type-control-review.json", "ten-type-start-snapshot.json",
        "ten-type-bounded-mark-control.json", "ten-type-bounded-marker-initial-failure.json",
        "ten-type-ghost-build.json", "ten-type-ghost-review.json", "ten-type-retained-ghost-directions.json",
        "ten-type-compact-review-0006.json", "ten-type-compact-review-0008.json",
        "ten-type-compact-review-0015.json", "ten-type-compact-review-0024.json",
        "data/ten-type-ghost-selected.txt", "data/ten-type-ghost-all.txt.gz",
    ]
    for name in local_sources:
        add("sources/algorithms/f4_matter_extension_20261213/" + name, HERE / name)
    for name in ("core.h", "big.h", "exactscalar.h", "native.b64", "prepare.py", "TENSORS.md", "receipt.json", "REPLAY.md"):
        relative = "algorithms/f4_seventh_extension_20261212/" + name
        add("sources/" + relative, ROOT / relative)
    for relative in ("algorithms/physical_to80_20261213/f4_schur333.json",):
        add("sources/" + relative, ROOT / relative)
    # Include every dependency actually pinned by the independent reviewer.
    reviewer = json.loads((HERE / "TEN_TYPE_COMPACT_REVIEW_REGISTRATION.json").read_bytes())
    for relative, expected in reviewer["source_sha256"].items():
        path = ROOT / relative
        assert file_digest(path) == expected
        if "sources/" + relative not in payload:
            add("sources/" + relative, path)

    ghost_source = HERE / "data/marked-ghosts.txt.gz"
    assert file_digest(ghost_source) == "94beeb117dcfa05263aa99ad6ce9129b465f956e6f44a67fcc53333cf4bf28a4"
    selected_ghosts = []
    with gzip.open(ghost_source, "rt") as stream:
        assert int(stream.readline()) == 190
        for unused in range(190):
            header = stream.readline()
            fields = list(map(int, header.split()))
            assert len(fields) == 8
            body = [stream.readline() for unused_row in range(fields[6])]
            label = "".join(map(str, fields[:4]))
            if label in LABELS:
                selected_ghosts.append(header + "".join(body))
        assert not stream.read().strip()
    assert len(selected_ghosts) == 4
    payload["coefficients/full-marked-ghosts-first-four.txt"] = ("4\n" + "".join(selected_ghosts)).encode()

    precursors, expanded = {}, {}
    for label in LABELS:
        prefix = "spec" if label == "0024" else "resume"
        path = work / f"{prefix}-{label}-compression.json"
        compressed = json.loads(path.read_bytes())
        assert compressed["files"]
        if prefix == "spec":
            assert compressed["all_round_trips_checked"]
        else:
            assert "last_elapsed_nanoseconds" in compressed
        for name, record in compressed["files"].items():
            saved = work / label / (name + ".gz")
            assert saved.stat().st_size == record["compressed_bytes"]
            assert file_digest(saved) == record["compressed_sha256"]
        precursors[label] = compressed["files"]
        expanded[label] = {}
        for name in ("scalar.txt", "marked.txt"):
            path = work / label / name
            if path.exists():
                expanded[label][name] = dict(bytes=path.stat().st_size, sha256=file_digest(path), payload_included=False)
        assert "scalar.txt" in expanded[label]

    manifest = dict(
        schema="complete-first-four-native-scalar-certificate-v1",
        full_spectator_types=53, full_spectator_copies=202,
        complete_input_types=list(LABELS), scalar_copies=COPIES, total_scalar_copies=sum(COPIES.values()),
        complete_tensor_representation="All exact S_(222) spectator coordinates, all full highest seed dictionaries, the complete integer scalar kernels, and every compact marked row. The archived recurrence and exact native inputs reconstruct every native tensor coefficient.",
        bundled_files={name: dict(bytes=len(data), sha256=digest(data)) for name, data in sorted(payload.items())},
        reproducible_precursors_not_bundled=precursors,
        original_expanded_outputs_not_bundled=expanded,
        original_receipt_count=len(closeout["receipts_and_logs"]),
        original_one_hour_attempt_passed=False, coupled_rank_asserted=False,
        all_1117_coupled_variables_still_required=True, score_credit=0, performance_credit=0,
    )
    payload["MANIFEST.json"] = (json.dumps(manifest, indent=2) + "\n").encode()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("xb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=9, mtime=0) as zipped:
            with tarfile.open(fileobj=zipped, mode="w|", format=tarfile.USTAR_FORMAT) as archive:
                for name, data in sorted(payload.items()):
                    item = tarfile.TarInfo(name)
                    item.size, item.mode, item.mtime = len(data), 0o644, 0
                    archive.addfile(item, io.BytesIO(data))
    with tarfile.open(args.output, "r:gz") as archive:
        members = archive.getmembers()
        assert [item.name for item in members] == sorted(payload)
        for item in members:
            assert item.isfile() and archive.extractfile(item).read() == payload[item.name]
    receipt = dict(
        passed=True, frozen_utc=datetime.now(timezone.utc).isoformat(),
        archive_file=args.output.name, archive_bytes=args.output.stat().st_size,
        archive_sha256=file_digest(args.output), manifest_sha256=digest(payload["MANIFEST.json"]),
        archived_files=len(payload), expanded_payload_bytes=sum(map(len, payload.values())),
        complete_scalar_copies=sum(COPIES.values()), full_spectator_types=53, full_spectator_copies=202,
        original_receipt_count=len(closeout["receipts_and_logs"]), all_original_logs_authenticated=True,
        every_archive_payload_round_trip_equal=True, original_attempt_passed=False,
        elapsed_nanoseconds=monotonic_ns()-started, cpu_nanoseconds=process_time_ns()-cpu,
        peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        producer_sha256=file_digest(Path(__file__)), score_credit=0, performance_credit=0,
    )
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
