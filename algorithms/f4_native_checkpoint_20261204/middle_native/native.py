"""ctypes interface to the exact full-colour native F4 opening kernel."""
import ctypes
from pathlib import Path
import random
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "f4_resume_20261204"))
from opened_gradient import literal_trace, marked_last, native_representation


class NativeOpening:
    def __init__(self, library, seed, prime, cache_entries=96000):
        self.prime, self.seed = int(prime), int(seed)
        self.generators, self.native_sha256 = native_representation()
        rng = random.Random(seed)
        self.coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)], dtype=np.int64)
        first = (self.coefficients[:4] @ self.generators.reshape(52, -1)).reshape(4, 26, 26) % prime
        self.first = np.ascontiguousarray(first, dtype=np.uint16)
        self.library = ctypes.CDLL(str(Path(library).resolve()))
        pointer_int = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS")
        pointer_unsigned = np.ctypeslib.ndpointer(dtype=np.uint16, ndim=1, flags="C_CONTIGUOUS")
        self.library.f4_open_create.argtypes = [ctypes.c_int, pointer_unsigned,
            np.ctypeslib.ndpointer(dtype=np.int16, ndim=1, flags="C_CONTIGUOUS"), ctypes.c_size_t]
        self.library.f4_open_create.restype = ctypes.c_void_p
        self.library.f4_open_destroy.argtypes = [ctypes.c_void_p]
        self.library.f4_open_error.restype = ctypes.c_char_p
        self.library.f4_open_evaluate.argtypes = [ctypes.c_void_p, pointer_int, ctypes.c_int,
            pointer_int, ctypes.c_int, pointer_int, pointer_int, ctypes.c_int, ctypes.c_int, pointer_unsigned]
        self.library.f4_open_evaluate.restype = ctypes.c_int
        self.library.f4_open_scalar.argtypes = [ctypes.c_void_p, pointer_int, pointer_int, ctypes.c_int, ctypes.c_int]
        self.library.f4_open_scalar.restype = ctypes.c_int
        self.library.f4_open_stats.argtypes = [ctypes.c_void_p,
            np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")]
        native = np.ascontiguousarray(self.generators, dtype=np.int16)
        self.pointer = self.library.f4_open_create(prime, self.first.reshape(-1), native.reshape(-1), cache_entries)
        if not self.pointer:
            raise RuntimeError(self.library.f4_open_error().decode())

    def opening(self, groups, phase):
        if phase not in (-1, 1):
            raise ValueError("native Taylor phase must be a sign")
        if not groups or not groups[0] or len(groups[0][-1]) not in (1, 2):
            raise ValueError("one first or second jet must be opened last")
        if any(len(t) != 1 for t in groups[0][:-1]) or any(len(t) != 1 for word in groups[1:] for t in word):
            raise ValueError("every remaining token must be a first jet")
        prefix = np.asarray([token[0] for token in groups[0][:-1]], dtype=np.int32)
        opened = np.asarray(groups[0][-1], dtype=np.int32)
        spectators = np.asarray([token[0] for word in groups[1:] for token in word], dtype=np.int32)
        lengths = np.asarray([len(word) for word in groups[1:]], dtype=np.int32)
        out = np.zeros((4 if len(opened) == 1 else 6) * 52, dtype=np.uint16)
        error = self.library.f4_open_evaluate(self.pointer, prefix, len(prefix), opened, len(opened),
            spectators, lengths, len(lengths), phase, out)
        if error:
            raise RuntimeError(self.library.f4_open_error().decode())
        return out.astype(np.int64).reshape(-1, 52)

    def middle(self, traces):
        groups, phase = literal_trace.validate_recipe(marked_last(traces))
        return self.opening(groups, phase)

    def partial(self, word, mask, phase=1):
        """Full native gradient of one marked trace on an exact Taylor submask."""
        if not word or len(word[-1]) not in (1, 2) or any(len(token) != 1 for token in word[:-1]):
            raise ValueError("one first or second jet must be opened last")
        pointer_int = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS")
        self.library.f4_open_partial.argtypes = [ctypes.c_void_p, pointer_int, ctypes.c_int,
            pointer_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            np.ctypeslib.ndpointer(dtype=np.uint16, ndim=1, flags="C_CONTIGUOUS")]
        self.library.f4_open_partial.restype = ctypes.c_int
        prefix = np.asarray([token[0] for token in word[:-1]], dtype=np.int32)
        opened = np.asarray(word[-1], dtype=np.int32)
        out = np.zeros((4 if len(opened) == 1 else 6) * 52, dtype=np.uint16)
        code = self.library.f4_open_partial(self.pointer, prefix, len(prefix), opened,
            len(opened), int(mask), int(phase), out)
        if code:
            raise RuntimeError(self.library.f4_open_error().decode())
        return out.astype(np.int64).reshape(-1, 52)

    def scalar(self, traces):
        groups, phase = literal_trace.validate_recipe(traces)
        if any(len(token) != 1 for word in groups for token in word):
            raise ValueError("native scalar trace interface requires only first jets")
        flat = np.asarray([token[0] for word in groups for token in word], dtype=np.int32)
        lengths = np.asarray([len(word) for word in groups], dtype=np.int32)
        value = self.library.f4_open_scalar(self.pointer, flat, lengths, len(lengths), phase)
        if value < 0:
            raise RuntimeError(self.library.f4_open_error().decode())
        return int(value)

    def terminal(self, traces):
        traces = tuple(tuple(tuple(token) for token in word) for word in traces)
        literal_trace.validate_recipe(traces)
        if any(len(token) != 1 for word in traces for token in word):
            raise ValueError("terminal derivative requires only first jets")
        out = np.zeros((4, 52), dtype=np.int64)
        for t, word in enumerate(traces):
            for position in range(len(word)):
                rotated = (word[position + 1:] + word[:position + 1],) + traces[:t] + traces[t + 1:]
                groups, phase = literal_trace.validate_recipe(rotated)
                out = (out + self.opening(groups, phase)) % self.prime
        return out

    def middle_action(self, traces):
        traces = tuple(tuple(tuple(token) for token in word) for word in traces)
        derivative = literal_trace.derivative(traces)
        out = np.zeros((4, 52), dtype=np.int64)
        scalar = 0
        for coefficient, target in derivative:
            out = (out + coefficient * self.terminal(target)) % self.prime
            scalar = (scalar + coefficient * self.scalar(target)) % self.prime
        return out, int(scalar)

    def statistics(self):
        out = np.zeros(6, dtype=np.uint64)
        self.library.f4_open_stats(self.pointer, out)
        return dict(zip(("opening_calls", "word_cache_hits", "word_cache_misses", "cached_word_matrices",
            "prefix_nodes", "Taylor_division_keys"), map(int, out)))

    def close(self):
        if self.pointer:
            self.library.f4_open_destroy(self.pointer)
            self.pointer = None

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
