"""Optional exact native backend for the independent ORIGINAL raw-log DP.

install() is an explicit scoped adapter. It patches only Relation.raw and
Relation.clear in this verifier process. The candidate's cyclic transfer is
not imported. Compilation occurs in the run directory and is included in
the verification cost. Every C++ integer operation is checked for overflow.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import ctypes
import operator
import subprocess

HERE = Path(__file__).resolve().parent
LIBRARY = None
STATS = {'contexts': 0, 'raw_calls': 0, 'integer_rows': 0}


def _integer(value, lower, upper):
    """Check the Python value before any narrowing ctypes conversion."""
    value = operator.index(value)
    assert lower <= value < upper, (value, lower, upper)
    return value


def _word(word, maximum):
    assert 1 <= len(word) <= maximum, len(word)
    return tuple(_integer(letter, 0, 5) for letter in word)


class RawRow(ctypes.Structure):
    _fields_ = [('mask', ctypes.c_uint64), ('weight', ctypes.c_uint64),
                ('used', ctypes.c_uint64), ('count', ctypes.c_uint64),
                ('coefficient', ctypes.c_int64)]


def _context(relation):
    if hasattr(relation, '_independent_raw_context'):
        return relation._independent_raw_context
    divisors = sorted(_integer(value, 0, 1 << 27)
                      for value in relation.project.divisors)
    lengths, letters, fields = [], [], []
    for word, entries in sorted(relation.catalog.items()):
        word = _word(word, 3)
        for entry in entries:
            assert len(entry) == 5, entry
            entry = (_integer(entry[0], 0, 4),
                     _integer(entry[1], 0, 256),
                     _integer(entry[2], 0, 1 << 27),
                     _integer(entry[3], 0, 4),
                     _integer(entry[4], -(1 << 63), 1 << 63))
            lengths.append(len(word))
            letters.extend(word)
            fields.extend(entry)
    pointer = LIBRARY.pf_raw_create(
        len(divisors), (ctypes.c_uint64 * len(divisors))(*divisors),
        len(lengths), (ctypes.c_int * len(lengths))(*lengths),
        (ctypes.c_int * len(letters))(*letters),
        (ctypes.c_int64 * len(fields))(*fields))
    if not pointer:
        raise ArithmeticError(LIBRARY.pf_raw_error().decode())
    relation._independent_raw_context = pointer
    STATS['contexts'] += 1
    return pointer


def native_raw(relation, word):
    word = _word(word, 31)
    pointer = _context(relation)
    rows = ctypes.POINTER(RawRow)()
    count = ctypes.c_uint64()
    status = LIBRARY.pf_raw_evaluate(pointer, len(word), (ctypes.c_int * len(word))(*word),
                                     ctypes.byref(rows), ctypes.byref(count))
    if status:
        raise ArithmeticError(LIBRARY.pf_raw_error().decode())
    result = Counter()
    for i in range(count.value):
        row = rows[i]
        assert row.count > 0
        result[row.mask, row.weight, row.used] += Fraction((-1) ** (row.count + 1) * row.coefficient,
                                                         2 * row.count)
    STATS['raw_calls'] += 1
    STATS['integer_rows'] += count.value
    # Original Relation.raw retains zero Counter entries. Returning the same
    # keys is unnecessary for multiplication, but preserve them for exact
    # dictionary comparisons where cancellations create an explicit zero.
    return result


def install(work):
    """Compile and explicitly replace the original raw DP in this process."""
    global LIBRARY
    import orthogonal_glueball_second_sources as sources
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    target = work / 'independent_pfaffian_raw.so'
    command = ['c++', '-O3', '-std=c++17', '-shared', '-fPIC',
               str(HERE / 'so11_pfaffian_native.cpp'), '-o', str(target)]
    subprocess.run(command, check=True)
    LIBRARY = ctypes.CDLL(str(target))
    LIBRARY.pf_raw_error.restype = ctypes.c_char_p
    LIBRARY.pf_raw_create.argtypes = [ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint64),
                                     ctypes.c_uint64, ctypes.POINTER(ctypes.c_int),
                                     ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int64)]
    LIBRARY.pf_raw_create.restype = ctypes.c_void_p
    LIBRARY.pf_raw_destroy.argtypes = [ctypes.c_void_p]
    LIBRARY.pf_raw_evaluate.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
                                       ctypes.POINTER(ctypes.POINTER(RawRow)), ctypes.POINTER(ctypes.c_uint64)]
    LIBRARY.pf_raw_evaluate.restype = ctypes.c_int
    original_raw, original_clear = sources.Relation.raw, sources.Relation.clear

    def clear(relation):
        original_clear(relation)
        pointer = getattr(relation, '_independent_raw_context', None)
        if pointer:
            LIBRARY.pf_raw_destroy(pointer)
            del relation._independent_raw_context

    sources.Relation.raw = native_raw
    sources.Relation.clear = clear
    return {'method': 'original_ordered_trace_log_DP_with_explicit_tile_count',
            'native_source_sha256': sha256((HERE / 'so11_pfaffian_native.cpp').read_bytes()).hexdigest(),
            'native_wrapper_sha256': sha256((HERE / 'so11_pfaffian_native.py').read_bytes()).hexdigest(),
            'compile_command': command, 'all_integer_operations_overflow_checked': True,
            'supported_scope': 'native first-jet words through length31, at most two marked paths of lengths1,2,3',
            'original_raw': original_raw, 'original_clear': original_clear}


def restore(record):
    import orthogonal_glueball_second_sources as sources
    sources.Relation.raw = record['original_raw']
    sources.Relation.clear = record['original_clear']
