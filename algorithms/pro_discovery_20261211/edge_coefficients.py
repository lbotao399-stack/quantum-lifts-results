"""Integer pure-odd trace coefficients by independent colour-edge matching."""
import ctypes
from collections import Counter
from functools import cache
from math import factorial, prod
from pathlib import Path
import os
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent


@cache
def backend():
    pinned=os.environ.get("QUANTUM_NATIVE_EDGE_LIBRARY")
    if pinned:
        directory=Path(pinned).resolve()
        output=directory
    else:
        if os.environ.get("QUANTUM_TRIAL_ENVELOPE"):
            raise ValueError("A frozen generic edge library must be prepared before task disclosure")
        directory = TemporaryDirectory(prefix="pure-native-edges-")
        output = Path(directory.name) / "pure_trace_edges.so"
        subprocess.run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC",
                        str(HERE / "pure_trace_edges.cpp"), "-o", str(output)], check=True)
    library = ctypes.CDLL(str(output))
    byte_array = np.ctypeslib.ndpointer(np.uint8, flags="C_CONTIGUOUS")
    coordinate_array = np.ctypeslib.ndpointer(np.uint32, flags="C_CONTIGUOUS")
    integer_array = np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")
    library.pure_frame.argtypes = [ctypes.c_int] * 3 + [byte_array, byte_array]
    library.pure_frame.restype = ctypes.c_void_p
    library.pure_rows.argtypes = [ctypes.c_void_p, ctypes.c_int, coordinate_array, integer_array]
    library.pure_rows.restype = ctypes.c_int
    library.pure_release.argtypes = [ctypes.c_void_p]
    library.pure_release.restype = None
    return directory, library


def coefficients(colours, shape, words, samples):
    if type(colours) is not int or not 3 <= colours <= 65535 or any(odd is not True or type(multiplicity) is not int or multiplicity <= 0 for odd, multiplicity in shape):
        raise ValueError("Pure odd non-Abelian SU(N) input with representable matrix-unit indices required")
    labels = [label for label, (_, count) in enumerate(shape) for _ in range(count)]
    length = len(labels)
    bound = 2**length * prod(factorial(count) for _, count in shape)
    if not 2 <= length <= 30 or bound >= 2**63:
        raise ValueError("The exact coefficient bound exceeds the implementation domain")
    if not words:
        return np.empty((len(samples), 0), dtype=np.int64)
    for word in words:
        content=[]
        if tuple(sorted(word))!=tuple(word):
            raise ValueError("Native multitraces must use their complete canonical order")
        for trace in word:
            if len(trace)<2 or any(type(label) is not int or not 0<=label<len(shape) for label in trace):
                raise ValueError("Invalid native trace labels or a length-one trace")
            if min(trace[k:]+trace[:k] for k in range(len(trace)))!=trace:
                raise ValueError("Native traces must use their canonical cyclic order")
            content.extend(trace)
        if Counter(content)!=Counter(labels):
            raise ValueError("A native trace word has inconsistent letter multiplicities")
    if any(len(point)!=length or any(not isinstance(site,(int,np.integer)) or not 0<=int(site)<colours*colours-1 for site in point) for point in samples):
        raise ValueError("Invalid independent traceless integer coefficient coordinates")
    traces = np.asarray([[2*letter + int(j+1 == len(trace))
                          for trace in word for j, letter in enumerate(trace)]
                         for word in words], np.uint8)
    if traces.shape != (len(words), length):
        raise ValueError("Inconsistent trace word length")
    points = np.asarray(samples, np.uint32)
    if points.shape != (len(samples), length):
        raise ValueError("Inconsistent coefficient monomial length")
    _, library = backend()
    frame = library.pure_frame(colours, length, len(words), np.asarray(labels, np.uint8), traces)
    if not frame:
        raise ValueError("The native word frame is invalid")
    try:
        result = np.empty((len(samples), len(words)), np.int64)
        if library.pure_rows(frame, len(samples), points, result):
            raise ValueError("Invalid traceless independent odd coordinates")
        return result
    finally:
        library.pure_release(frame)

