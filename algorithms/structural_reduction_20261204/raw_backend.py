"""Independent original trace-log DP, with literal spectator multiplication.

The candidate uses marked cyclic tilings and a binomial spectator formula.
This verifier backend retains the original tile count, every ordinary
presentation, and every spectator multiplication. Only the added commuting
bulk-path exponent extends the public native implementation.
"""
from collections import Counter, OrderedDict
from fractions import Fraction
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import ctypes
import operator
import subprocess

from dressed_relations import DressedRelation, ENCODED_S, ORDERED_S


HERE = Path(__file__).resolve().parent
LIBRARY = None
STATS = {'contexts': 0, 'raw_calls': 0, 'integer_rows': 0,
         'maximum_raw_word_length': 0, 'maximum_local_bulk_degree': 0,
         'long_word_python_fallbacks': 0, 'cache_peak_polynomial_states': 0,
         'cache_evictions': 0, 'oversized_polynomials_not_cached': 0}


class PolynomialCache:
    """Exact eviction only: bounded total polynomial states, not just keys."""
    def __init__(self, function, states=100000, keys=1024):
        self.function, self.states, self.keys = function, states, keys
        self.data = OrderedDict()
        self.used = 0

    def __call__(self, *arguments):
        if arguments in self.data:
            value = self.data.pop(arguments)
            self.data[arguments] = value
            return value
        value = self.function(*arguments)
        cost = max(1, len(value))
        if cost > self.states:
            STATS['oversized_polynomials_not_cached'] += 1
            return value
        while self.data and (self.used + cost > self.states or len(self.data) >= self.keys):
            _, previous = self.data.popitem(last=False)
            self.used -= max(1, len(previous))
            STATS['cache_evictions'] += 1
        self.data[arguments] = value
        self.used += cost
        assert self.used <= self.states and len(self.data) <= self.keys
        STATS['cache_peak_polynomial_states'] = max(STATS['cache_peak_polynomial_states'], self.used)
        return value

    def cache_clear(self):
        self.data.clear()
        self.used = 0


class Row(ctypes.Structure):
    _fields_ = [('mask', ctypes.c_uint64), ('weight', ctypes.c_uint64),
                ('used', ctypes.c_uint64), ('bulk', ctypes.c_uint64),
                ('count', ctypes.c_uint64), ('coefficient', ctypes.c_int64)]


def integer(value, lower, upper):
    value = operator.index(value)
    if not lower <= value < upper:
        raise ValueError((value, lower, upper))
    return value


def compile_backend(work):
    global LIBRARY
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    target = work / 'original_bulk_pfaffian.so'
    command = ['c++', '-O3', '-std=c++17', '-shared', '-fPIC',
               str(HERE / 'raw_pfaffian.cpp'), '-o', str(target)]
    subprocess.run(command, check=True)
    LIBRARY = ctypes.CDLL(str(target))
    LIBRARY.pf_raw_error.restype = ctypes.c_char_p
    LIBRARY.pf_raw_create.argtypes = [ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64),
                                     ctypes.c_uint64, ctypes.POINTER(ctypes.c_int),
                                     ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int64),
                                     ctypes.c_uint64]
    LIBRARY.pf_raw_create.restype = ctypes.c_void_p
    LIBRARY.pf_raw_destroy.argtypes = [ctypes.c_void_p]
    LIBRARY.pf_raw_evaluate.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
                                       ctypes.POINTER(ctypes.POINTER(Row)), ctypes.POINTER(ctypes.c_uint64)]
    LIBRARY.pf_raw_evaluate.restype = ctypes.c_int
    return {'method': 'original_ordered_log_DP_and_literal_spectator_product',
            'compile_command': command,
            'source_sha256': sha256((HERE / 'raw_pfaffian.cpp').read_bytes()).hexdigest(),
            'wrapper_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
            'binary_sha256': sha256(target.read_bytes()).hexdigest(),
            'overflow_checked': True,
            'local_bulk_truncation': 'min(original bulk degree,31); a supported trace has at most31 letters and at most15 bulk tiles.'}


class IndependentDressedRelation(DressedRelation):
    def __init__(self, power, spec):
        super().__init__(power, spec)
        for name in ('raw', 'trace', 'commuting_log'):
            setattr(self, name, PolynomialCache(getattr(self, name).__wrapped__))

    def literal_product(self, words, commuting):
        # Iterate through every original factor. No binomial formula and no
        # recursion whose depth grows with the unbounded family parameter.
        polynomial = {(0, 0, 0, 0): Fraction(1)}
        local = self.commuting_log if commuting else self.trace
        for word in words:
            polynomial = self.mul(polynomial, local(word))
            if not polynomial:
                break
        return polynomial

    def context(self):
        if LIBRARY is None:
            raise RuntimeError('Compile the independent backend inside the run first.')
        if hasattr(self, '_raw_context'):
            return self._raw_context
        divisors = sorted(integer(value, 0, 1 << 27) for value in self.project.divisors)
        lengths, letters, fields = [], [], []
        for word, entries in sorted(self.catalog.items()):
            if not 1 <= len(word) <= 3:
                raise ValueError('Unsupported path length')
            encoded = [integer(value, 0, 5) for value in word]
            for entry in entries:
                if len(entry) != 6:
                    raise ValueError('Every path needs its explicit bulk degree.')
                values = [integer(entry[0], 0, 4), integer(entry[1], 0, 256),
                          integer(entry[2], 0, 1 << 27), integer(entry[3], 0, 4),
                          integer(entry[4], 0, 32), integer(entry[5], -(1 << 63), 1 << 63)]
                lengths.append(len(encoded))
                letters.extend(encoded)
                fields.extend(values)
        pointer = LIBRARY.pf_raw_create(
            len(divisors), (ctypes.c_uint64 * len(divisors))(*divisors),
            len(lengths), (ctypes.c_int * len(lengths))(*lengths),
            (ctypes.c_int * len(letters))(*letters),
            (ctypes.c_int64 * len(fields))(*fields), min(self.doubles, 31))
        if not pointer:
            raise ArithmeticError(LIBRARY.pf_raw_error().decode())
        self._raw_context = pointer
        STATS['contexts'] += 1
        return pointer

    def raw(self, word):
        if not word:
            raise ValueError('An empty trace is not a native word.')
        if len(word) > 31:
            STATS['long_word_python_fallbacks'] += 1
            return DressedRelation.raw(self, word)
        encoded = [integer(value, 0, 5) for value in word]
        rows, count = ctypes.POINTER(Row)(), ctypes.c_uint64()
        status = LIBRARY.pf_raw_evaluate(self.context(), len(encoded),
                                        (ctypes.c_int * len(encoded))(*encoded),
                                        ctypes.byref(rows), ctypes.byref(count))
        if status:
            raise ArithmeticError(LIBRARY.pf_raw_error().decode())
        result = Counter()
        for i in range(count.value):
            row = rows[i]
            if not 0 < row.count <= len(word) or row.bulk > self.doubles:
                raise ArithmeticError('Invalid native trace state')
            result[row.mask, row.weight, row.used, row.bulk] += Fraction(
                (-1) ** (row.count + 1) * row.coefficient, 2 * row.count)
            STATS['maximum_local_bulk_degree'] = max(STATS['maximum_local_bulk_degree'], row.bulk)
        STATS['raw_calls'] += 1
        STATS['integer_rows'] += count.value
        STATS['maximum_raw_word_length'] = max(STATS['maximum_raw_word_length'], len(word))
        return {key: value for key, value in result.items() if value}

    def coefficient(self, words):
        words = tuple(tuple(word) for word in words)
        if self.closed:
            if ENCODED_S not in words:
                return Fraction()
            reduced = list(words)
            reduced.remove(ENCODED_S)
            words = tuple(reduced)
        numerator = self.finish(self.literal_product(words, False))
        return Fraction(numerator, prod(factorial(n) for n in Counter(words).values()))

    def commuting_coefficient(self, words):
        words = tuple(tuple(word) for word in words)
        sign = 1
        if self.closed:
            if ORDERED_S not in words:
                return Fraction()
            reduced = list(words)
            reduced.remove(ORDERED_S)
            words = tuple(reduced)
            sign = -1
        numerator = sign * self.finish(self.literal_product(words, True))
        return Fraction(numerator, prod(factorial(n) for n in Counter(words).values()))

    def clear(self):
        super().clear()
        pointer = getattr(self, '_raw_context', None)
        if pointer:
            LIBRARY.pf_raw_destroy(pointer)
            del self._raw_context
