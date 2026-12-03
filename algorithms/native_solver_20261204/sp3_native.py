"""Complete Sp trace cochains in the repository's native Taylor convention.

This module imports definitions only.  It never reads an archived sector,
candidate, rank, kernel, identity matrix, evaluation frame, or detector.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import ctypes
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import permutations, product
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from flint import fmpz_mat, nmod_mat
from scipy.sparse import csr_matrix


ROOT = Path(__file__).resolve().parents[2]
RUNTIME = ROOT / "algorithms/su3_independent_prime_20261118/runtime"
RT = RUNTIME / "work/sp3-native.nosync"
sys.path.insert(0, str(RT))
import sp_environment
from sp_dimensions import multiplicity_parts
from fortuity.full import words as fw
from fortuity.full.letters import is_ferm
from fortuity.full.evalg import Frame, nferm
from fortuity.full.wordenum import multitraces_with_content


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def encoded(word):
    return [[[a, b, list(theta)] for a, b, theta in trace] for trace in word]


def decoded(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                 for trace in word)


def save_json(path, value):
    path = Path(path)
    raw = (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if path.suffix == ".gz":
        raw = gzip.compress(raw, mtime=0)
    path.write_bytes(raw)
    return hashlib.sha256(raw).hexdigest()


def source_inputs():
    paths = {Path(__file__).resolve(), RT / "trace_frame_bmn_rank_threadsafe_v1.cpp"}
    for module in tuple(sys.modules.values()):
        value = getattr(module, "__file__", None)
        if value:
            path = Path(value).resolve()
            if path.is_relative_to(RUNTIME) and path.suffix == ".py":
                paths.add(path)
    result = []
    for path in sorted(paths):
        assert "sp3_omega" not in str(path)
        assert "positive_sector" not in str(path)
        result.append({"path": str(path.relative_to(ROOT)), "sha256": sha256(path),
                       "bytes": path.stat().st_size})
    return result


@lru_cache(None)
def contents(weight, length):
    if min(weight) < 0 or length < 0 or sum(weight) < length:
        return ()
    maximum = sum(weight) - length + 1
    alphabet = []
    for a, b in product(range(weight[0] + 1), range(weight[1] + 1)):
        for bits in product((0, 1), repeat=3):
            value = (a, b) + bits
            if 1 <= sum(value) <= maximum and all(value[k] <= weight[k] for k in range(5)):
                alphabet.append((value, (a, b, tuple(k for k, bit in enumerate(bits) if bit))))
    alphabet.sort(reverse=True)
    result = []

    def visit(start, remaining, left, letters):
        if not left:
            if not any(remaining):
                result.append(tuple(sorted(letters)))
            return
        if sum(remaining) < left:
            return
        for index in range(start, len(alphabet)):
            value, letter = alphabet[index]
            maximum_count = min([left] + [remaining[k] // value[k]
                                        for k in range(5) if value[k]])
            for count in range(1, maximum_count + 1):
                visit(index + 1, tuple(remaining[k] - count * value[k] for k in range(5)),
                      left - count, letters + (letter,) * count)

    visit(0, weight, length, ())
    return tuple(result)


@lru_cache(None)
def content_patterns(weight, length):
    result = Counter()
    for letters in contents(weight, length):
        counts = Counter(letters)
        bosons = tuple(sorted((count for letter, count in counts.items()
                               if not is_ferm(letter)), reverse=True))
        fermions = tuple(sorted((count for letter, count in counts.items()
                                if is_ferm(letter)), reverse=True))
        result[bosons, fermions] += 1
    return tuple((bosons, fermions, count) for (bosons, fermions), count in sorted(result.items()))


def dimensions(weight, length, rank):
    """Exact Sp-character singlets, followed by all Weyl raising differences."""
    result = Counter()
    for spin, spin_sign in ((0, 1), (1, -1)):
        for perm in permutations(range(3)):
            shifted = (weight[0] + spin, weight[1] - spin) + tuple(
                weight[2 + j] + perm[j] - j for j in range(3))
            sign = spin_sign * (-1) ** sum(x > y for k, x in enumerate(perm) for y in perm[k + 1:])
            for bosons, fermions, count in content_patterns(shifted, length):
                result[sum(fermions)] += sign * count * multiplicity_parts(bosons, fermions, rank)
    assert all(value >= 0 for value in result.values())
    return {degree: value for degree, value in sorted(result.items()) if value}


@lru_cache(maxsize=100000)
def canonical(word):
    result = sp_environment.canonical({word: 1})
    if not result:
        return 0, ()
    assert len(result) == 1
    value, sign = next(iter(result.items()))
    assert sign in (-1, 1)
    return sign, value


def shape(word):
    def cyclic(labels):
        return min(value[i:] + value[:i] for value in (labels, labels[::-1])
                   for i in range(len(labels)))
    return tuple(sorted(cyclic(tuple((a + b, len(theta)) for a, b, theta in trace))
                        for trace in word))


def raising(word, operator):
    result = Counter()
    for trace_index, trace in enumerate(word):
        for position, (a, b, theta) in enumerate(trace):
            if operator == 3:
                if not b:
                    continue
                factor, letter = a + 1, (a + 1, b - 1, theta)
            else:
                source, target = (1, 0) if operator == 1 else (2, 1)
                if source not in theta or target in theta:
                    continue
                factor = 1
                letter = (a, b, tuple(sorted(target if x == source else x for x in theta)))
            changed = word[:trace_index] + (trace[:position] + (letter,) + trace[position + 1:],) + word[trace_index + 1:]
            sign, value = canonical(changed)
            if sign:
                result[value] += sign * factor
    return {word: value for word, value in result.items() if value}


def highest_weights(weight, length):
    """Solve every exact raising equation on every formal trace shape."""
    blocks = defaultdict(set)
    for letters in contents(weight, length):
        for word in multitraces_with_content(letters):
            sign, value = canonical(word)
            if sign:
                blocks[shape(value)].add(value)
    result = defaultdict(list)
    totals = {"formal_trace_words": sum(map(len, blocks.values())), "trace_shapes": len(blocks),
              "raising_rows": 0, "raising_columns": 0, "highest_weight_columns": 0}
    for _, values in sorted(blocks.items()):
        words = sorted(values)
        equations = [{(i, word): coefficient for i in (1, 2, 3)
                      for word, coefficient in raising(source, i).items()} for source in words]
        keys = sorted({key for row in equations for key in row})
        lookup = {key: index for index, key in enumerate(keys)}
        matrix = fmpz_mat(len(keys), len(words))
        for column, row in enumerate(equations):
            for key, coefficient in row.items():
                matrix[lookup[key], column] = coefficient
        kernel, dimension = matrix.nullspace()
        totals["raising_rows"] += len(keys)
        totals["raising_columns"] += len(words)
        for column in range(dimension):
            coefficients = [int(kernel[i, column]) for i in range(len(words))]
            divisor = math.gcd(*coefficients)
            if next(value for value in coefficients if value) < 0:
                divisor = -divisor
            coefficients = [value // divisor for value in coefficients]
            assert (matrix * fmpz_mat([[value] for value in coefficients])).is_zero()
            row = {word: value for word, value in zip(words, coefficients) if value}
            degrees = {nferm(word) for word in row}
            assert len(degrees) == 1
            result[degrees.pop()].append(row)
    totals["highest_weight_columns"] = sum(map(len, result.values()))
    return dict(sorted(result.items())), totals


@lru_cache(maxsize=100000)
def differential(word):
    result = Counter()
    for source, coefficient in fw.Q_multi(word).items():
        sign, value = canonical(source)
        if sign:
            result[value] += sign * coefficient
    return tuple((word, value) for word, value in result.items() if value)


def q(row):
    result = Counter()
    for word, coefficient in row.items():
        for value, factor in differential(word):
            result[value] += coefficient * factor
    return {word: value for word, value in result.items() if value}


def combine(rows, coefficients):
    result = Counter()
    iterator = coefficients.items() if isinstance(coefficients, dict) else enumerate(coefficients)
    for index, coefficient in iterator:
        if coefficient:
            for word, value in rows[index].items():
                result[word] += coefficient * value
    return {word: value for word, value in result.items() if value}


def sparse_matrix(rows, words=None):
    if words is None:
        words = sorted({word for row in rows for word in row})
    lookup = {word: index for index, word in enumerate(words)}
    entries, indices, starts = [], [], [0]
    for row in rows:
        for word, value in row.items():
            entries.append(int(value))
            indices.append(lookup[word])
        starts.append(len(entries))
    maximum = max(map(abs, entries), default=0)
    assert maximum < 2**63
    return csr_matrix((np.asarray(entries, np.int64), indices, starts),
                      shape=(len(rows), len(words))), words


def pivots(matrix):
    reduced, rank = matrix.rref()
    columns, column = [], 0
    for row in range(rank):
        while not reduced[row, column]:
            column += 1
        columns.append(column)
        column += 1
    return columns


def rank_minor(values, prime):
    array = np.asarray(values)
    matrix = nmod_mat(array.tolist(), prime)
    columns = pivots(matrix)
    if not columns:
        return {"rank": 0, "rows": [], "columns": [], "determinant": 1}
    rows = pivots(nmod_mat(array[:, columns].T.tolist(), prime))
    determinant = int(nmod_mat(array[np.ix_(rows, columns)].tolist(), prime).det())
    assert len(rows) == len(columns) and determinant
    return {"rank": len(rows), "rows": rows, "columns": columns, "determinant": determinant}


def formal_rank(rows, prime, mode="optimized"):
    """Independent support components replace an unnecessary full dense zero bank."""
    matrix, words = sparse_matrix(rows)
    if mode == "baseline":
        record = rank_minor(matrix.toarray(), prime)
        record["components"] = 1
        record["dense_entries_initialized"] = int(matrix.shape[0] * matrix.shape[1])
        return record, matrix, words
    # Connected row/word components are an exact permutation block diagonalization.
    parent = list(range(len(rows)))
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    first = {}
    for i, row in enumerate(rows):
        for word in row:
            if word in first:
                a, b = root(i), root(first[word])
                if a != b:
                    parent[a] = b
            else:
                first[word] = i
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        if row:
            groups[root(i)].append(i)
    all_rows, all_columns, determinants, components = [], [], [], []
    word_ids = {word: i for i, word in enumerate(words)}
    initialized = 0
    for source in sorted(groups.values(), key=lambda x: x[0]):
        columns = sorted({word_ids[word] for i in source for word in rows[i]})
        block = matrix[np.ix_(source, columns)].toarray()
        info = rank_minor(block, prime)
        all_rows.extend(source[i] for i in info["rows"])
        all_columns.extend(columns[i] for i in info["columns"])
        determinants.append(info["determinant"])
        initialized += int(block.size)
        components.append({"rows": len(source), "columns": len(columns), "rank": info["rank"],
                           "determinant": info["determinant"]})
    return {"rank": len(all_rows), "rows": all_rows, "columns": all_columns,
            "determinant": math.prod(determinants) % prime, "components": components,
            "dense_entries_initialized": initialized}, matrix, words


def library(workdir, colours, prime):
    path = Path(workdir) / f"frame_{colours}_{prime}.so"
    if not path.exists():
        source = RT / "trace_frame_bmn_rank_threadsafe_v1.cpp"
        subprocess.run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC",
                        f"-DTRACE_FRAME_MATRIX_SIZE={colours}", f"-DTRACE_FRAME_PRIME={prime}",
                        str(source), "-o", str(path)], check=True)
    result = ctypes.CDLL(str(path))
    result.trace_frame_error.restype = ctypes.c_char_p
    result.trace_frame_evaluate.argtypes = [ctypes.c_int] * 5 + [ctypes.c_void_p] * 3 + [ctypes.c_int] + [ctypes.c_void_p] * 3
    result.trace_frame_evaluate.restype = ctypes.c_int
    return result


def integer_frame(rank, points, degree, alphabet, seed, prime):
    frame = Frame(rank, points, degree + 1, [degree], alphabet, seed=seed, p=prime, group="Sp")
    rng = np.random.default_rng(seed)
    integers = {}
    for letter in sorted(frame.L):
        odd, template = frame.L[letter]
        values = np.zeros(template.shape, dtype=np.int64)
        for matrix in values.reshape(-1, 2 * rank, 2 * rank):
            a = rng.integers(-2, 3, size=(rank, rank), dtype=np.int64)
            upper_b = np.triu(rng.integers(-2, 3, size=(rank, rank), dtype=np.int64))
            upper_c = np.triu(rng.integers(-2, 3, size=(rank, rank), dtype=np.int64))
            b = upper_b + np.triu(upper_b, 1).T
            c = upper_c + np.triu(upper_c, 1).T
            matrix[:rank, :rank], matrix[:rank, rank:] = a, b
            matrix[rank:, :rank], matrix[rank:, rank:] = c, -a.T
        assert int(np.max(np.abs(values), initial=0)) <= 2
        zero, eye = np.zeros((rank, rank), dtype=np.int64), np.eye(rank, dtype=np.int64)
        form = np.block([[zero, eye], [-eye, zero]])
        assert not np.any(values.swapaxes(-1, -2) @ form + form @ values)
        integers[letter] = (odd, values)
        frame.L[letter] = (odd, values % prime)
    frame.integer_letters = integers
    return frame


def native_values(words, frame, lib):
    ids = {letter: index for index, letter in enumerate(sorted(frame.L), 1)}
    parities, offsets, pieces, offset = [0], [0], [], 0
    for letter in sorted(ids):
        degree, values = frame.L[letter]
        parities.append(degree)
        offsets.append(offset)
        part = np.ascontiguousarray(values, dtype=np.int64).reshape(-1)
        offset += len(part)
        pieces.append(part)
    parities = np.asarray(parities, np.int32)
    offsets = np.asarray(offsets, np.uint64)
    matrices = np.concatenate(pieces)
    raw, starts = bytearray(), [0]
    for word in words:
        for trace in word:
            raw.extend(ids[letter] for letter in trace)
            raw.append(0)
        starts.append(len(raw))
    starts = np.asarray(starts, np.uint64)
    raw = np.frombuffer(bytes(raw), np.uint8)
    values = np.empty((len(words), frame.ncols), np.int64)
    success = lib.trace_frame_evaluate(frame.k, frame.P, frame.degrees[0], frame.p, len(ids),
        parities.ctypes.data, offsets.ctypes.data, matrices.ctypes.data, len(words),
        starts.ctypes.data, raw.ctypes.data, values.ctypes.data)
    assert success == 0, lib.trace_frame_error()
    return values


def evaluate(rows, degree, alphabet, samples, rank, prime, lib, controls=False):
    if isinstance(samples, dict):
        from sp3_blocks import evaluate as evaluate_blocks
        return evaluate_blocks(rows, degree, samples, rank, prime, lib, controls, sys.modules[__name__])
    width = sum(len(columns) for _, _, columns in samples)
    words = sorted({word for row in rows for word in row})
    if not words:
        return np.zeros((len(rows), width), dtype=np.int64)
    assert all(nferm(word) == degree for word in words)
    ids = {word: index for index, word in enumerate(words)}
    entries, indices, starts = [], [], [0]
    for row in rows:
        for word, coefficient in row.items():
            coefficient = Fraction(coefficient)
            entries.append(coefficient.numerator * pow(coefficient.denominator, -1, prime) % prime)
            indices.append(ids[word])
        starts.append(len(entries))
    assert max(np.diff(starts), default=0) * (prime - 1) ** 2 < 2**63
    coefficients = csr_matrix((np.asarray(entries, np.int64), indices, starts), shape=(len(rows), len(words)))
    result = []
    for sample_index, (points, seed, keep) in enumerate(samples):
        frame = integer_frame(rank, points, degree, alphabet, seed, prime)
        output = np.zeros((len(rows), len(keep)), dtype=np.int64)
        for begin in range(0, len(words), 3072):
            end = min(begin + 3072, len(words))
            values = native_values(words[begin:end], frame, lib)
            output = (output + coefficients[:, begin:end] @ values[:, keep]) % prime
            if controls and sample_index == 0 and begin == 0:
                choice = sorted(set(np.linspace(0, end - begin - 1, min(8, end - begin), dtype=int)))
                expected = frame.eval_words([words[begin + i] for i in choice], dtype=np.int64)
                np.testing.assert_array_equal(values[choice], expected)
        result.append(output)
    return np.column_stack(result)


def character_frame(rows, dim, degree, alphabet, rank, prime, lib, seed):
    points = math.ceil((dim + 12) / (degree + 1))
    samples = [[min(8, points - i), seed + 6151 * i,
                list(range(min(8, points - i) * (degree + 1)))] for i in range(0, points, 8)]
    table = evaluate(rows, degree, alphabet, samples, rank, prime, lib, controls=True)
    for k in range(32):
        columns = pivots(nmod_mat(table.tolist(), prime))
        assert len(columns) <= dim
        if len(columns) == dim:
            break
        extra = [8, seed + 6151 * (points + 8 * k), list(range(8 * (degree + 1)))]
        samples.append(extra)
        table = np.column_stack((table, evaluate(rows, degree, alphabet, [extra], rank, prime, lib)))
    else:
        raise ValueError(("incomplete native frame", rank, degree, dim, len(columns)))
    source_rows = pivots(nmod_mat(table[:, columns].T.tolist(), prime))
    determinant = int(nmod_mat(table[np.ix_(source_rows, columns)].tolist(), prime).det())
    assert len(source_rows) == dim and determinant
    chosen, offset, compact = set(columns), 0, []
    for n, seed, jj in samples:
        selected = [j for j in jj if offset + j in chosen]
        if selected:
            compact.append([n, seed, selected])
        offset += len(jj)
    return table[:, columns], {"rank": rank, "degree": degree, "dimension": dim,
        "formal_rows": len(rows), "minor_rows": source_rows, "determinant": determinant,
        "prime": prime, "samples": compact, "alphabet": alphabet}


def rational_reconstruction(value, modulus):
    if not value:
        return Fraction(0)
    r, s, t, u = modulus, int(value), 0, 1
    bound = math.isqrt((modulus - 1) // 2)
    while abs(s) > bound:
        quotient = r // s
        r, s, t, u = s, r - quotient * s, u, t - quotient * u
    if not u or abs(u) > bound or math.gcd(s, u) != 1:
        raise ValueError("rational reconstruction requires more primes")
    result = Fraction(s, u)
    assert (result.numerator - value * result.denominator) % modulus == 0
    return result


def clear_rows(rows):
    result, denominators = [], []
    for row in rows:
        divisor = math.lcm(*(Fraction(value).denominator for value in row.values()))
        denominators.append(divisor)
        result.append({key: int(value * divisor) for key, value in row.items() if value})
    return result, denominators


def polynomial_bound(rows, rank, length, degree):
    maximum = max((sum(abs(value) for value in row.values()) for row in rows), default=0)
    return maximum * math.factorial(degree) * (4 * rank) ** length


def export_rows(rows):
    return [[[str(coefficient), encoded(word)] for word, coefficient in sorted(row.items())]
            for row in rows]
