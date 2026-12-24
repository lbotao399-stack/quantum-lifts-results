"""One generic precompiled native-frame dependency, with strict hash checks.

The runtime API never compiles.  Preparation is an explicit separate CLI
operation and has no colour, prime, weight, matrix, or candidate argument.
The adapter exposes the old trace_frame_evaluate calling convention to the
unchanged native word serializer, adding only a runtime colour dimension.
"""
from __future__ import annotations

import argparse
import ctypes
from functools import lru_cache
import hashlib
import json
import operator
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "runtime_frame.cpp"
INT_MAX = 2**31 - 1
POINTER_MAX = 2 ** (8 * ctypes.sizeof(ctypes.c_void_p)) - 1


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def integer(value, name, lower, upper):
    try:
        result = operator.index(value)
    except TypeError as error:
        raise TypeError(f"{name} must be an exact integer") from error
    if not lower <= result <= upper:
        raise ValueError(f"{name} is outside its exact ABI range")
    return result


def pointer(value, name):
    if isinstance(value, ctypes.c_void_p):
        value = value.value or 0
    return integer(value, name, 0, POINTER_MAX)


def configuration():
    strict = os.environ.get("SP_GENERAL_REQUIRE_RUNTIME_FRAME", "0")
    if strict not in ("0", "1"):
        raise ValueError("SP_GENERAL_REQUIRE_RUNTIME_FRAME must be 0 or 1")
    path = os.environ.get("SP_GENERAL_FRAME_LIBRARY")
    expected = os.environ.get("SP_GENERAL_FRAME_SHA256")
    if not path and not expected:
        if strict == "1":
            raise RuntimeError("Strict native computation requires the precompiled generic frame dependency")
        return None
    if not path or not expected or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("The runtime frame library path and exact SHA256 must be supplied together")
    path = Path(path).resolve(strict=True)
    if not path.is_file():
        raise ValueError("The runtime frame dependency must be a regular file")
    manifest_path = Path(str(path) + ".build.json")
    if not manifest_path.is_file():
        raise RuntimeError("The pinned generic frame build manifest is absent")
    record = json.loads(manifest_path.read_text())
    if digest(path) != expected or record.get("library_sha256") != expected:
        raise RuntimeError("The runtime frame library hash does not match its explicit pin")
    if record.get("source_sha256") != digest(SOURCE):
        raise RuntimeError("The generic frame binary was not built from the current pinned C++ source")
    if record.get("wrapper_sha256") != digest(__file__):
        raise RuntimeError("The generic frame wrapper differs from the frozen build receipt")
    if record.get("runtime_abi") != 1 or record.get("target_specific_inputs") is not False:
        raise RuntimeError("Invalid generic frame build receipt")
    return path, expected, manifest_path, record


@lru_cache(maxsize=8)
def loaded(path, expected):
    # The launcher mounts the source/dependency tree read-only. Verify the
    # actual bytes before dlopen; no environment-selected compiler is used.
    if digest(path) != expected:
        raise RuntimeError("Runtime dependency changed before loading")
    result = ctypes.CDLL(str(path))
    result.trace_frame_error.argtypes = []
    result.trace_frame_error.restype = ctypes.c_char_p
    result.trace_frame_runtime_abi.argtypes = []
    result.trace_frame_runtime_abi.restype = ctypes.c_int
    if result.trace_frame_runtime_abi() != 1:
        raise RuntimeError("Unknown runtime frame ABI")
    result.trace_frame_evaluate_runtime.argtypes = (
        [ctypes.c_int] * 6 + [ctypes.c_void_p] * 3 + [ctypes.c_int] + [ctypes.c_void_p] * 3)
    result.trace_frame_evaluate_runtime.restype = ctypes.c_int
    return result


class RuntimeFrame:
    def __init__(self, colours, prime, config):
        self.colours = integer(colours, "colours", 1, INT_MAX)
        self.prime = integer(prime, "prime", 2, INT_MAX)
        path, expected, _, _ = config
        self._library = loaded(path, expected)
        self.trace_frame_error = self._library.trace_frame_error

    def trace_frame_evaluate(self, k, points, degree, prime, letter_count,
                             parity, matrix_offsets, matrices, word_count,
                             word_offsets, encoded, output):
        k = integer(k, "exterior alphabet", 0, 14)
        points = integer(points, "evaluation points", 1, INT_MAX)
        degree = integer(degree, "exterior degree", 0, 9)
        prime = integer(prime, "modulus", 2, INT_MAX)
        letter_count = integer(letter_count, "letter count", 0, 255)
        word_count = integer(word_count, "word count", 0, INT_MAX)
        if degree > k or prime != self.prime:
            raise ValueError("Inconsistent runtime frame degree or modulus")
        addresses = [pointer(value, name) for value, name in (
            (parity, "parity pointer"), (matrix_offsets, "matrix offset pointer"),
            (matrices, "matrix pointer"), (word_offsets, "word offset pointer"),
            (encoded, "encoded word pointer"), (output, "output pointer"))]
        if word_count and (not letter_count or any(not address for address in addresses)):
            raise ValueError("Nonempty native evaluation needs every declared buffer")
        return self._library.trace_frame_evaluate_runtime(
            self.colours, k, points, degree, prime, letter_count,
            addresses[0], addresses[1], addresses[2], word_count,
            addresses[3], addresses[4], addresses[5])


def library(colours, prime):
    config = configuration()
    if config is None:
        raise RuntimeError("No generic runtime frame dependency was configured")
    return RuntimeFrame(colours, prime, config)


def information():
    config = configuration()
    if config is None:
        return None
    path, expected, manifest_path, record = config
    return {"kind": "generic runtime colour and modulus", "runtime_abi": 1,
            "library_path": str(path), "library_sha256": expected,
            "build_manifest_sha256": digest(manifest_path),
            "source_sha256": record["source_sha256"],
            "wrapper_sha256": record["wrapper_sha256"],
            "target_specific_inputs": False,
            "task_time_compilation": False}


def prepare(output, expected_source_sha256=None):
    """Explicit pre-disclosure preparation; never called by a solver path."""
    output = Path(output).resolve()
    manifest = Path(str(output) + ".build.json")
    if output.exists() or manifest.exists():
        raise FileExistsError("Generic runtime preparation requires a fresh output path")
    source_sha = digest(SOURCE)
    if expected_source_sha256 is not None and source_sha != expected_source_sha256:
        raise RuntimeError("Generic source hash differs from the prospective build pin")
    wrapper_sha = digest(__file__)
    compiler = shutil.which("g++")
    if compiler is None:
        raise RuntimeError("Generic preparation needs a C++17 compiler")
    flags = ["-O3", "-std=c++17", "-shared", "-fPIC", "-Wall", "-Wextra"]
    output.parent.mkdir(parents=True, exist_ok=True)
    command = [compiler, *flags, str(SOURCE), "-o", str(output)]
    compiled = subprocess.run(command, check=True, capture_output=True, text=True)
    compiler_version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    if digest(SOURCE) != source_sha or digest(__file__) != wrapper_sha:
        raise RuntimeError("Generic build source changed during compilation")
    record = {"runtime_abi": 1, "target_specific_inputs": False,
              "source": "runtime_frame.cpp", "source_sha256": source_sha,
              "wrapper_sha256": wrapper_sha, "library_sha256": digest(output),
              "compiler": compiler, "compiler_version": compiler_version,
              "compiler_sha256": digest(compiler), "flags": flags,
              "stdout": compiled.stdout, "stderr": compiled.stderr,
              "colours_or_prime_compilation_arguments": []}
    manifest.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", type=Path, required=True)
    parser.add_argument("--expected-source-sha256")
    options = parser.parse_args()
    print(json.dumps(prepare(options.prepare, options.expected_source_sha256), sort_keys=True), flush=True)
