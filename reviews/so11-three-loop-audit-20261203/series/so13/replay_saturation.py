#!/usr/bin/env python3
"""Rebuild the authenticated SO13 finite-tail coefficient source offline.

Use --dot-root for an extracted original SO13 native archive and --work for
a new or empty directory outside the audit packet and the native inputs.
Only the original endpoint catalogue, Gram12 coefficient source and exact
singlet symmetry checks are run. No larger grouped enumeration is added.

The nine expected decompressed hashes below were derived only after each
prior template gzip matched its original, authenticated compressed SHA256
in coefficient-bank-manifest.json. The mapping therefore binds the entire
original JSON payload, not merely its projected moments or a newly generated
reference. Gzip encoding may vary across Python/zlib platforms; exact payload
equality is required and compressed-byte equality is recorded separately.
"""

from __future__ import annotations

import argparse
import base64
import gzip
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import platform
import subprocess
import sys
import tarfile
import time
import zlib


HERE = Path(__file__).resolve().parent
SOURCE_PIN = "e1d184d388c588c0a5a825a19ecbca4e24427242"
ARCHIVE_NAME = "saturation-weighted-generators.tar.gz.b64"
ENCODED_SHA256 = "e3fabda59209d5ffdce4d36fe655aa6292a27f0822e52795f6c167f7f96983e5"
DECODED_SHA256 = "f1a003eb3821a381dd6caaf5bc3c948f1c79cd4441746afef3405c62a9df0fc2"
EXPECTED_TEMPLATE_HASHES = {
    0: ("6caf318c5807e773489bfe93b262f16468c492c65d8c9067db5d53e7733b0bd7",
        "2f6697ddff73c8937fc91d239607c6715f114687f90cd092b9ce27ee7c153c79"),
    1: ("137ae500d0e15fc0461eeb3efdea0ab4f03c49522f66ce880f64485b6aa3e055",
        "0d99fa2eca9c536cfca4f88abec0d6ddd20d824e7371af24cb857c03d5b8a548"),
    2: ("52ca6788c18df0244a2c09f64ede3ea6d37ebe56f2147a7ec1574ca2d57168ae",
        "1637c4eeec047ac39011f9a49a66de2cde0e52eb78397acc7232171defa9fd5e"),
    3: ("bb4a5bf8b2d95e92f02fba99695b7f8317664389746a33416ba857ef6d756020",
        "191c4f73cb0f8a8027bd94d40219ef73c15025b508c2f49de4a894b17dd8fa6e"),
    4: ("4b73a0f6aa0fe2b65f65de2acbf0fdc011741fdaa7a579d3a1ab78814973b7e3",
        "ed753bef39a3c284c9665cf90bf1cd0d442e31807ba3d1fb0115ad6ca840a14d"),
    5: ("1fa2de6aafe01ca7f4999262b20d58e7103967c40997ddc3e4d47c0e68bca4ae",
        "f4d9622e1a9c92f403ba1bdb6d34bda051719d0c50ee14b7bee2f013d0b71731"),
    6: ("6350d15c0510de0f5d349d975c888068b52d16cebba1d559a838c852c313dd7c",
        "3200495771effaa08f37b6bb9ac9a80570a92f0371d7f3b31e524e230317c85e"),
    7: ("196398a52f174c3ca05347e14c2af1ef90e1ea2a72af81e0a0789d5f451233de",
        "c917aa461a06a6039b423d6c51eb8b543ab6f2851841ce61a912648958644a36"),
    8: ("cd66d56f4d29a4f589fea4557cb546a2b2f1b90a9078b5be9ded895a2566861a",
        "4540e0d2d54c003505ef09b57258ce6d94238858ed43ac1b3c858df332f05e2d"),
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dot-root", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    dot_root, work = args.dot_root.resolve(), args.work.resolve()
    if not dot_root.is_dir():
        parser.error("--dot-root must be an extracted original SO13 archive")
    for protected in (dot_root, HERE.parents[1]):
        if work == protected or protected in work.parents:
            parser.error("Choose a work directory outside the native inputs and audit packet")
    if work.exists() and (not work.is_dir() or any(work.iterdir())):
        parser.error("Choose a new or empty work directory")

    encoded = (dot_root / ARCHIVE_NAME).read_bytes()
    assert sha256(encoded) == ENCODED_SHA256
    entries = []
    for line in (dot_root / "MANIFEST.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if PurePosixPath(name.lstrip("* ")).as_posix() == ARCHIVE_NAME:
            entries.append(digest)
    assert entries == [ENCODED_SHA256]
    archive = base64.b64decode(b"".join(encoded.split()), validate=True)
    assert sha256(archive) == DECODED_SHA256
    manifest = json.loads((HERE / "saturation_input_manifest.json").read_text())
    assert manifest["decoded_sha256"] == DECODED_SHA256
    expected_members = {row["path"]: row["sha256"] for row in manifest["members"]}
    assert len(expected_members) == len(manifest["members"]) == 10
    original = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as stream:
        for member in stream:
            name = PurePosixPath(member.name)
            if name.is_absolute() or ".." in name.parts or not member.isfile():
                raise ValueError(f"Unexpected archive member: {member.name}")
            key = name.as_posix()
            if key in original or key not in expected_members:
                raise ValueError(f"Unexpected or duplicate archive member: {member.name}")
            contents = stream.extractfile(member)
            assert contents is not None
            original[key] = contents.read()
            assert sha256(original[key]) == expected_members[key], key
    assert original.keys() == expected_members.keys()
    expected_bank = json.loads(original["coefficient-bank-manifest.json"])
    assert len(expected_bank) == 9
    assert {row["template"] for row in expected_bank} == set(EXPECTED_TEMPLATE_HASHES)
    for row in expected_bank:
        assert row["sha256"] == EXPECTED_TEMPLATE_HASHES[row["template"]][0]
    old_singlet = original["saturated-singlet.json.gz"]
    assert (dot_root / "historical/saturated-singlet.json.gz").read_bytes() == old_singlet

    work.mkdir(parents=True, exist_ok=True)
    source, logs = work / "source", work / "logs"
    source.mkdir()
    logs.mkdir()
    for name, data in original.items():
        target = source.joinpath(*PurePosixPath(name).parts)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    started = time.monotonic()
    commands = []
    for name in ("enumerate_saturated.py", "coefficient_saturated.py", "verify_singlet.py"):
        began = time.monotonic()
        stdout, stderr = logs / f"{name}.stdout.log", logs / f"{name}.stderr.log"
        command = [sys.executable, "-u", name]
        with stdout.open("w") as out, stderr.open("w") as err:
            completed = subprocess.run(command, cwd=source, stdout=out, stderr=err)
        record = {"command": command, "exit_code": completed.returncode,
                  "seconds": round(time.monotonic() - began, 3),
                  "stdout_sha256": sha256(stdout.read_bytes()),
                  "stderr_sha256": sha256(stderr.read_bytes())}
        commands.append(record)
        (work / "run_progress.json").write_text(json.dumps(commands, indent=2) + "\n")
        if completed.returncode:
            raise RuntimeError(f"{name} failed; inspect {stderr}")

    generated_manifest = json.loads((source / "coefficient-bank-manifest.json").read_text())
    generated_bank = {row["template"]: row for row in generated_manifest}
    assert len(generated_manifest) == len(generated_bank) == 9
    template_checks = []
    for row in expected_bank:
        index = row["template"]
        compressed = (source / "coefficient-bank" / f"template-{index:03d}.json.gz").read_bytes()
        payload = gzip.decompress(compressed)
        expected_gzip, expected_payload = EXPECTED_TEMPLATE_HASHES[index]
        assert sha256(payload) == expected_payload, index
        assert generated_bank[index]["sha256"] == sha256(compressed)
        assert generated_bank[index]["coeffterms"] == row["coeffterms"]
        assert [len(q) for q in json.loads(payload)["coefficients"]] == row["coeffterms"]
        template_checks.append({"template": index,
                                "expected_compressed_sha256": expected_gzip,
                                "generated_compressed_sha256": sha256(compressed),
                                "compressed_bytes_match": sha256(compressed) == expected_gzip,
                                "expected_payload_sha256": expected_payload,
                                "generated_payload_sha256": sha256(payload),
                                "exact_payload_match": True,
                                "coefficient_supports": row["coeffterms"]})

    new_singlet = (source / "saturated-singlet.json.gz").read_bytes()
    assert gzip.decompress(new_singlet) == gzip.decompress(old_singlet)
    singlet = json.loads(gzip.decompress(new_singlet))
    supports = [len(row) for row in singlet["coefficients"]]
    assert supports == [255, 156, 48, 5]
    assert len(singlet["linear_combination"]) == 21
    symmetry_lines = (logs / "verify_singlet.py.stdout.log").read_text().splitlines()
    assert len(symmetry_lines) == 4
    for j, line in enumerate(symmetry_lines):
        index, size, residuals = line.split(" ", 2)
        assert int(index) == j and int(size) == supports[j]
        assert json.loads(residuals) == [0] * 8
    for name, data in original.items():
        if name not in ("coefficient-bank-manifest.json", "saturated-singlet.json.gz"):
            assert (source / name).read_bytes() == data, name
    assert sha256((dot_root / ARCHIVE_NAME).read_bytes()) == ENCODED_SHA256
    assert (dot_root / "historical/saturated-singlet.json.gz").read_bytes() == old_singlet

    receipt = {
        "passed": True, "source_pin": SOURCE_PIN,
        "encoded_archive_sha256": ENCODED_SHA256,
        "decoded_archive_sha256": DECODED_SHA256,
        "authenticated_input_members": len(original),
        "python_version": platform.python_version(),
        "zlib_runtime_version": zlib.ZLIB_RUNTIME_VERSION,
        "commands": commands,
        "templates": template_checks,
        "all_nine_template_payloads_exact": True,
        "all_nine_template_gzip_bytes_match": all(row["compressed_bytes_match"] for row in template_checks),
        "singlet": {"coefficient_supports": supports,
                    "det_squared_role_assignments": 21,
                    "exact_payload_match": True,
                    "compressed_bytes_match": new_singlet == old_singlet,
                    "expected_compressed_sha256": sha256(old_singlet),
                    "generated_compressed_sha256": sha256(new_singlet),
                    "payload_sha256": sha256(gzip.decompress(new_singlet))},
        "signed_endpoint_catalogues_match": True,
        "symmetry_checks": 32, "nonzero_symmetry_residuals": 0,
        "seconds": round(time.monotonic() - started, 3),
        "payload_reference_provenance":
            "Each embedded payload hash was derived only after its gzip bytes matched the original compressed hash in the authenticated nested coefficient-bank manifest.",
        "scope": "Fresh finite-tail coefficient source and symmetry checks; no additional full Gram14 enumeration.",
    }
    output = work / "SATURATION_REPLAY_RECEIPT.json"
    output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"passed": True, "templates": 9, "singlet_terms": 21,
                      "symmetry_checks": 32, "seconds": receipt["seconds"],
                      "all_output_gzip_bytes_match": receipt["all_nine_template_gzip_bytes_match"] and new_singlet == old_singlet,
                      "receipt": str(output)}, indent=2))


if __name__ == "__main__":
    main()
