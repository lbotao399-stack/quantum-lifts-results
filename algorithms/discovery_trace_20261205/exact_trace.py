"""Bounded integer native trace evaluation with prime-independent reuse.

The output is in the existing exterior-subset and native letter order.
No cochain, relation, rank, answer or random seed is an input cache key.
"""
from __future__ import annotations

from collections import OrderedDict
import ctypes
import hashlib
import math
from pathlib import Path
import struct
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
MAX_INTEGER = 2**63 - 1


def checked_word_bound(length, degree, matrix_size, entry_bound):
    if any(not isinstance(x, int) for x in (length, degree, matrix_size, entry_bound)):
        raise TypeError("Integer bound parameters must be integers")
    if length < 2 or not 0 <= degree <= length or matrix_size < 1 or entry_bound < 0:
        raise ValueError("Invalid integer word bound")
    bound = math.factorial(degree) * (matrix_size * max(entry_bound, 1)) ** length
    if bound > MAX_INTEGER:
        raise OverflowError(f"Proved integer word bound {bound} exceeds signed int64")
    return bound


class ExactTraceEvaluator:
    def __init__(self, workdir, cache_bytes=128 * 1024**2):
        self.workdir = Path(workdir)
        self.workdir.mkdir(parents=True, exist_ok=True)
        if not isinstance(cache_bytes, int) or cache_bytes < 0:
            raise ValueError("Cache budget must be a nonnegative integer")
        self.cache_limit = cache_bytes
        self.cache_bytes = 0
        self.cache = OrderedDict()
        self.frames = {}
        self.libraries = {}
        self.statistics = dict(word_requests=0, computed_words=0, cache_hits=0,
                               native_batches=0, maximum_word_bound=0,
                               cache_accounted_peak_bytes=0, evicted_words=0)

    def library(self, workdir, colours, prime):
        """Drop-in library constructor; integer arithmetic is independent of p."""
        if not isinstance(colours, int) or colours <= 0:
            raise ValueError("Positive matrix size required")
        if colours not in self.libraries:
            source = HERE / "integer_trace.cpp"
            # The source digest prevents stale binary reuse after a source edit.
            digest = hashlib.sha256(source.read_bytes()).hexdigest()[:16]
            output = self.workdir / f"integer_trace_{colours}_{digest}.so"
            if not output.exists():
                subprocess.run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC",
                                f"-DTRACE_FRAME_MATRIX_SIZE={colours}",
                                str(source), "-o", str(output)], check=True)
            lib = ctypes.CDLL(str(output))
            lib.trace_frame_error.restype = ctypes.c_char_p
            lib.trace_frame_evaluate.argtypes = ([ctypes.c_int] * 5 +
                [ctypes.c_void_p] * 3 + [ctypes.c_int] + [ctypes.c_void_p] * 3)
            lib.trace_frame_evaluate.restype = ctypes.c_int
            self.libraries[colours] = lib
        return self.libraries[colours]

    def _inputs(self, frame):
        k, points = int(frame.k), int(frame.P)
        if len(frame.degrees) != 1:
            raise ValueError("One homogeneous exterior degree is required")
        degree = int(frame.degrees[0])
        if not 0 <= degree <= min(k, 9) or k > 14 or points < 1:
            raise ValueError("Unsupported complete exterior frame")
        letters = sorted(frame.integer_letters)
        if len(letters) > 255 or set(letters) != set(frame.L):
            raise ValueError("Incomplete or oversized signed integer alphabet")
        ids = {letter: i for i, letter in enumerate(letters, 1)}
        parity, offsets, pieces = [0], [0], []
        offset, size, entry_bound = 0, None, 0
        for letter in letters:
            odd, values = frame.integer_letters[letter]
            if odd not in (0, 1) or frame.L[letter][0] != odd:
                raise ValueError("Every native letter must have degree zero or one")
            raw = np.asarray(values)
            if raw.dtype != np.dtype(np.int64) or raw.ndim != 4:
                raise TypeError("Signed int64 letter tensors are required")
            if size is None:
                size = int(raw.shape[-1])
            if raw.shape != (points, math.comb(k, odd), size, size) or size <= 0:
                raise ValueError("Incorrect native letter tensor shape")
            public = np.asarray(frame.L[letter][1])
            if public.shape != raw.shape or not np.array_equal(public, raw % int(frame.p)):
                raise ValueError("Signed integer and modular frame tensors disagree")
            if raw.size:
                # Convert before absolute value: numpy int64 abs(INT64_MIN) overflows.
                entry_bound = max(entry_bound, abs(int(raw.min())), abs(int(raw.max())))
            if entry_bound > MAX_INTEGER:
                raise OverflowError("Signed input entry exceeds the supported bound")
            pieces.append(np.ascontiguousarray(raw).reshape(-1))
            parity.append(odd)
            offsets.append(offset)
            offset += raw.size
        if size is None:
            raise ValueError("A nonempty integer alphabet is required")
        parity = np.asarray(parity, np.int32)
        offsets = np.asarray(offsets, np.uint64)
        matrices = np.concatenate(pieces)
        # Full byte equality, not equality of a cryptographic digest, decides
        # mathematical cache identity. Python hashing is only a lookup aid.
        frame_key = (struct.pack("<5Q", k, points, degree, size, len(ids)) +
                     parity.tobytes() + offsets.tobytes() + matrices.tobytes() +
                     repr(letters).encode("utf-8"))
        known = self.frames.get(frame_key)
        if known is not None:
            frame_key = known[0]
        return (k, points, degree, size, entry_bound, ids, parity, offsets,
                matrices, frame_key)

    def _encode(self, word, ids, parity, degree, size, entry_bound):
        raw, actual_degree, length = bytearray(), 0, 0
        if not word:
            raise ValueError("Empty multitrace is not a positive-length input")
        for trace in word:
            if len(trace) < 2:
                raise ValueError("Native traceless words require traces of length at least two")
            for letter in trace:
                try:
                    index = ids[letter]
                except KeyError as error:
                    raise ValueError("Letter absent from complete frame") from error
                raw.append(index)
                actual_degree += int(parity[index])
                length += 1
            raw.append(0)
        if actual_degree != degree:
            raise ValueError("Word exterior degree does not equal the frame degree")
        bound = checked_word_bound(length, degree, size, entry_bound)
        self.statistics["maximum_word_bound"] = max(self.statistics["maximum_word_bound"], bound)
        return bytes(raw)

    def _remember(self, key, values):
        # Account every array payload, encoded word and shared complete frame,
        # plus an explicit bookkeeping allowance. This is not an RSS bound;
        # complete process RSS is separately measured in execution receipts.
        cost = values.nbytes + len(key[1]) + 320
        frame_cost = len(key[0]) + 256
        if cost + frame_cost > self.cache_limit:
            return
        while self.cache_bytes + cost + (0 if key[0] in self.frames else frame_cost) > self.cache_limit:
            old_key, (_, old_cost) = self.cache.popitem(last=False)
            self.cache_bytes -= old_cost
            old_frame = self.frames[old_key[0]]
            old_frame[1] -= 1
            if not old_frame[1]:
                self.cache_bytes -= len(old_frame[0]) + 256
                del self.frames[old_key[0]]
            self.statistics["evicted_words"] += 1
        known = self.frames.get(key[0])
        if known is None:
            known = [key[0], 0]
            self.frames[key[0]] = known
            self.cache_bytes += frame_cost
        known[1] += 1
        key = (known[0], key[1])
        copied = values.copy()
        copied.flags.writeable = False
        self.cache[key] = (copied, cost)
        self.cache_bytes += cost
        self.statistics["cache_accounted_peak_bytes"] = max(
            self.statistics["cache_accounted_peak_bytes"], self.cache_bytes)

    def integer_values(self, words, frame):
        """Return every signed integer trace/exterior coordinate, never residues."""
        (k, points, degree, size, entry_bound, ids, parity, offsets,
         matrices, frame_key) = self._inputs(frame)
        columns = points * math.comb(k, degree)
        encoded = [self._encode(word, ids, parity, degree, size, entry_bound) for word in words]
        output = np.empty((len(words), columns), np.int64)
        missing, positions = [], {}
        self.statistics["word_requests"] += len(words)
        for i, word in enumerate(encoded):
            key = (frame_key, word)
            old = self.cache.get(key)
            if old is not None:
                output[i] = old[0]
                self.cache.move_to_end(key)
                self.statistics["cache_hits"] += 1
            else:
                if word not in positions:
                    positions[word] = []
                    missing.append(word)
                positions[word].append(i)
        if missing:
            starts = np.asarray([0] + list(np.cumsum([len(word) for word in missing])), np.uint64)
            raw = np.frombuffer(b"".join(missing), np.uint8)
            computed = np.empty((len(missing), columns), np.int64)
            lib = self.library(self.workdir, size, 0)
            success = lib.trace_frame_evaluate(k, points, degree, 0, len(ids),
                parity.ctypes.data, offsets.ctypes.data, matrices.ctypes.data, len(missing),
                starts.ctypes.data, raw.ctypes.data, computed.ctypes.data)
            if success:
                raise ValueError(lib.trace_frame_error().decode("utf-8"))
            for word, values in zip(missing, computed):
                for i in positions[word]:
                    output[i] = values
                self._remember((frame_key, word), values)
            self.statistics["computed_words"] += len(missing)
            self.statistics["native_batches"] += 1
        return output

    def native_values(self, words, frame, lib):
        prime = int(frame.p)
        if not 2 <= prime <= MAX_INTEGER:
            raise ValueError("Positive supported residue characteristic required")
        return self.integer_values(words, frame) % prime

    def clear(self):
        self.cache.clear()
        self.frames.clear()
        self.cache_bytes = 0


def install(native, workdir, cache_bytes=128 * 1024**2):
    """Install only the arithmetic backend; all scientific solver code is intact."""
    evaluator = ExactTraceEvaluator(workdir, cache_bytes)
    original_inputs = native.source_inputs
    native.library = evaluator.library
    native.native_values = evaluator.native_values

    def source_inputs():
        result = original_inputs()
        for path in (HERE / "exact_trace.py", HERE / "integer_trace.cpp"):
            result.append({"path": str(path.relative_to(native.ROOT)),
                           "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                           "bytes": path.stat().st_size})
        return result

    native.source_inputs = source_inputs
    return evaluator
