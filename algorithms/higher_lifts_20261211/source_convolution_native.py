"""Per-instance exact native convolution; all other source operations stay native."""
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
import ctypes
import operator
import subprocess
import time

HERE = Path(__file__).resolve().parent


class Row(ctypes.Structure):
    _fields_ = [('mask', ctypes.c_uint64), ('weight', ctypes.c_uint64),
                ('bulk', ctypes.c_uint64), ('low', ctypes.c_uint64),
                ('high', ctypes.c_int64)]


assert ctypes.sizeof(Row) == 40


def integer(value, lower, upper):
    value = operator.index(value)
    if not lower <= value < upper:
        raise ArithmeticError(('Native convolution integer is out of range', value, lower, upper))
    return value


def rows(polynomial):
    denominator = lcm(*(value.denominator for value in polynomial.values()))
    result = (Row * len(polynomial))()
    for row, ((mask, weight, used, bulk), value) in zip(result, polynomial.items()):
        assert used == 0
        coefficient = integer(value.numerator * (denominator // value.denominator), -(1 << 127), 1 << 127)
        row.mask = integer(mask, 0, 64)
        row.weight = integer(weight, 0, 1 << 27)
        row.bulk = integer(bulk, 0, 3)
        row.low = coefficient & ((1 << 64) - 1)
        row.high = coefficient >> 64
    return result, denominator


class NativeConvolution:
    def __init__(self, relation, library, verify_every_convolution=False):
        assert relation.letters == 25 and relation.pf_degree == 23
        assert relation.doubles == 2 and relation.mask == 63 and relation.used == 0
        assert not relation.closed
        self.library = library
        self.original = relation.mul
        self.verify_every_convolution = verify_every_convolution
        self.calls = self.pairs = self.output_entries = 0
        self.native_processor_ns = self.complete_processor_ns = self.reference_processor_ns = 0
        self.mismatches = []
        divisors = sorted(integer(value, 0, 1 << 27) for value in relation.project.divisors)
        self.pointer = library.so19_convolution_create(len(divisors), (ctypes.c_uint64 * len(divisors))(*divisors))
        if not self.pointer:
            raise ArithmeticError(library.so19_convolution_error().decode())

    def __call__(self, left, right):
        started = time.process_time_ns()
        a, a_denominator = rows(left)
        b, b_denominator = rows(right)
        output = ctypes.POINTER(Row)()
        count = ctypes.c_uint64()
        native_started = time.process_time_ns()
        status = self.library.so19_convolution_evaluate(self.pointer, len(a), a, len(b), b,
                                                        ctypes.byref(output), ctypes.byref(count))
        self.native_processor_ns += time.process_time_ns() - native_started
        if status:
            raise ArithmeticError(self.library.so19_convolution_error().decode())
        denominator = a_denominator * b_denominator
        result = {(row.mask, row.weight, 0, row.bulk):
                  Fraction((int(row.high) << 64) + int(row.low), denominator)
                  for row in (output[index] for index in range(count.value))}
        self.complete_processor_ns += time.process_time_ns() - started
        self.calls += 1
        self.pairs += len(a) * len(b)
        self.output_entries += len(result)
        if self.verify_every_convolution:
            reference_started = time.process_time_ns()
            expected = self.original(left, right)
            self.reference_processor_ns += time.process_time_ns() - reference_started
            if result != expected:
                self.mismatches.append({'convolution': self.calls,
                    'differences': [[key, str(result.get(key, 0)), str(expected.get(key, 0))]
                                    for key in sorted(set(result) | set(expected))
                                    if result.get(key, 0) != expected.get(key, 0)]})
        return result

    def statistics(self):
        return {'convolutions': self.calls, 'input_pairs': self.pairs, 'output_entries': self.output_entries,
                'native_processor_ns': self.native_processor_ns,
                'packing_and_native_and_restoration_processor_ns': self.complete_processor_ns,
                'reference_processor_ns': self.reference_processor_ns,
                'every_convolution_compared': self.verify_every_convolution,
                'mismatch_count': len(self.mismatches)}

    def close(self):
        if self.pointer:
            self.library.so19_convolution_destroy(self.pointer)
            self.pointer = None


def compile_library(directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / 'so19_source_convolution.so'
    assert not target.exists(), 'Each native control preserves its compiled library.'
    source = HERE / 'source_convolution_native.cpp'
    command = ['c++', '-O3', '-std=c++17', '-shared', '-fPIC', str(source), '-o', str(target)]
    started = time.monotonic_ns()
    subprocess.run(command, check=True)
    elapsed = time.monotonic_ns() - started
    library = ctypes.CDLL(str(target))
    library.so19_convolution_error.restype = ctypes.c_char_p
    library.so19_convolution_create.argtypes = [ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64)]
    library.so19_convolution_create.restype = ctypes.c_void_p
    library.so19_convolution_destroy.argtypes = [ctypes.c_void_p]
    library.so19_convolution_destroy.restype = None
    library.so19_convolution_evaluate.argtypes = [ctypes.c_void_p, ctypes.c_uint64, ctypes.POINTER(Row),
                                                ctypes.c_uint64, ctypes.POINTER(Row),
                                                ctypes.POINTER(ctypes.POINTER(Row)), ctypes.POINTER(ctypes.c_uint64)]
    library.so19_convolution_evaluate.restype = ctypes.c_int
    return library, {'source_sha256': sha256(source.read_bytes()).hexdigest(),
                     'wrapper_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
                     'binary_sha256': sha256(target.read_bytes()).hexdigest(),
                     'compile_command': command, 'compile_wall_ns': elapsed,
                     'support': 'Exact full polynomial convolution for used=0, six odd markers, bulk degree at most two, scalar radix-eight codes with digits at most five; checked signed128 coefficients.',
                     'overflow_policy': 'Any input, product, sign or sum outside the checked integer range raises an error; no result is accepted.'}
