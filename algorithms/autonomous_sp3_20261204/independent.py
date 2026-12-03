"""Independent Q0 and literal integer exterior-matrix verification.

This module imports no native construction, trace, differential, frame,
character, kernel or elimination code. It reads printed mathematical outputs.
"""
import argparse
import gzip
import hashlib
import json
import math
import time
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def decode(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def odd(letter):
    return len(letter[2]) % 2 == 0


@cache
def cyclic(trace):
    if len(trace) < 2:
        return 0, ()
    current, phase, possibilities = trace, 1, {}
    for _ in trace:
        if current in possibilities and possibilities[current] != phase:
            return 0, ()
        possibilities[current] = phase
        if odd(current[0]) and sum(map(odd, current[1:])) % 2:
            phase = -phase
        current = current[1:] + current[:1]
    first = min(possibilities)
    return possibilities[first], first


@cache
def trace_canonical(trace):
    sign, forward = cyclic(trace)
    reverse_sign, backward = cyclic(trace[::-1])
    if not sign or not reverse_sign:
        return 0, ()
    degree = sum(map(odd, trace))
    reverse_sign *= (-1) ** (len(trace) + degree * (degree - 1) // 2)
    if forward == backward and sign != reverse_sign:
        return 0, ()
    return (sign, forward) if forward < backward else (reverse_sign, backward)


@cache
def canonical(word):
    phase, traces = 1, []
    for trace in word:
        sign, normalized = trace_canonical(trace)
        if not sign:
            return 0, ()
        phase *= sign
        traces.append(normalized)
    odd_traces = [trace for trace in traces if sum(map(odd, trace)) % 2]
    if len(set(odd_traces)) != len(odd_traces):
        return 0, ()
    phase *= (-1) ** sum(left > right for i, left in enumerate(odd_traces) for right in odd_traces[i + 1:])
    return phase, tuple(sorted(traces))


@cache
def letter_derivative(letter):
    a, b, theta = letter
    assert theta in ((), (0,)), "This independently checked panel uses one scalar flavour."
    result = []
    for u in range(a + 1):
        for v in range(b + 1):
            if not theta:
                if u + v and a + b - u - v:
                    result.append((1, (u, v, ()), (a - u, b - v, ())))
            else:
                if u + v:
                    result.append((1, (u, v, ()), (a - u, b - v, (0,))))
                if a + b - u - v:
                    result.append((-1, (u, v, (0,)), (a - u, b - v, ())))
    return tuple(result)


@cache
def derivative_word(word):
    phase, result = 1, Counter()
    for i, trace in enumerate(word):
        for j, letter in enumerate(trace):
            for coefficient, left, right in letter_derivative(letter):
                changed = trace[:j] + (left, right) + trace[j + 1:]
                sign, target = canonical(word[:i] + (changed,) + word[i + 1:])
                if sign:
                    result[target] += phase * coefficient * sign
            if odd(letter):
                phase = -phase
    return tuple((word, coefficient) for word, coefficient in result.items() if coefficient)


def derivative(row):
    answer = Counter()
    for word, coefficient in row.items():
        for target, value in derivative_word(word):
            answer[target] += coefficient * value
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


@cache
def masks(k, degree):
    return tuple(sum(1 << i for i in selected) for selected in combinations(range(k), degree))


@cache
def wedge_pairs(k, left_degree, right_degree):
    targets = {mask: i for i, mask in enumerate(masks(k, left_degree + right_degree))}
    pairs = []
    for i, left in enumerate(masks(k, left_degree)):
        for j, right in enumerate(masks(k, right_degree)):
            if left & right:
                continue
            inversions = sum((right & ((1 << bit) - 1)).bit_count() for bit in range(k) if left & (1 << bit))
            pairs.append((i, j, (-1) ** inversions, targets[left | right]))
    return tuple(pairs)


class IntegerFrame:
    def __init__(self, rank, points, degree, alphabet, seed, base_prime):
        self.rank, self.points, self.degree, self.k = rank, points, degree, degree + 1
        self.n = 2 * rank
        rng = np.random.default_rng(seed)
        omega = np.zeros((self.n, self.n), dtype=np.int64)
        omega[:rank, rank:] = np.eye(rank, dtype=np.int64)
        omega[rank:, :rank] = -np.eye(rank, dtype=np.int64)
        self.letters = {}
        for letter in sorted(alphabet):
            parity = int(odd(letter))
            raw = rng.integers(0, base_prime, (points, self.k if parity else 1, self.n, self.n), dtype=np.int64)
            symmetric = (raw + raw.swapaxes(-1, -2)) % base_prime
            generic = (-omega @ symmetric) % base_prime
            centred = np.where(generic > base_prime // 2, generic - base_prime, generic)
            integer = np.sign(centred) * (np.abs(centred) % 3)
            assert abs(integer).max() <= 2
            assert not (integer.swapaxes(-1, -2) @ omega + omega @ integer).any()
            self.letters[letter] = integer, parity

    def multiply(self, left, left_degree, right, right_degree, matrix):
        result_shape = (self.points, math.comb(self.k, left_degree + right_degree)) + ((self.n, self.n) if matrix else ())
        result = np.zeros(result_shape, dtype=np.int64)
        # Every intermediate is a single trace/word of length at most ten.
        # The integer per-word bound below is below 2**63. No coefficients
        # of the rational source are multiplied in signed int64 arithmetic.
        for i, j, sign, target in wedge_pairs(self.k, left_degree, right_degree):
            product = left[:, i] @ right[:, j] if matrix else left[:, i] * right[:, j]
            result[:, target] += sign * product
        return result, left_degree + right_degree

    def evaluate_polynomial(self, polynomial):
        traces = sorted({trace for word in polynomial for trace in word})
        values, stack, previous = {}, [], ()
        for trace in traces:
            prefix = 0
            while prefix < min(len(trace), len(previous)) and trace[prefix] == previous[prefix]:
                prefix += 1
            del stack[prefix:]
            if not stack:
                stack.append(self.letters[trace[0]])
            for letter in trace[len(stack):]:
                left, left_degree = stack[-1]
                right, right_degree = self.letters[letter]
                stack.append(self.multiply(left, left_degree, right, right_degree, True))
            matrix, degree = stack[-1]
            values[trace] = np.trace(matrix, axis1=-2, axis2=-1), degree
            previous = trace
        answer = np.zeros((self.points, math.comb(self.k, self.degree)), dtype=object)
        stack, previous = [], ()
        for word, coefficient in sorted(polynomial.items()):
            prefix = 0
            while prefix < min(len(word), len(previous)) and word[prefix] == previous[prefix]:
                prefix += 1
            del stack[prefix:]
            if not stack:
                stack.append(values[word[0]])
            for trace in word[len(stack):]:
                left, left_degree = stack[-1]
                right, right_degree = values[trace]
                stack.append(self.multiply(left, left_degree, right, right_degree, False))
            value, degree = stack[-1]
            assert degree == self.degree
            answer += int(coefficient) * value.astype(object)
            previous = word
        return answer.reshape(-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    assert __debug__
    started = time.monotonic_ns()
    explicit, certificate, frames = [read(args.work / name) for name in
                                    ("spaces.json.gz", "certificate.json.gz", "frames.json.gz")]
    words = list(map(decode, explicit["dictionary"]))
    unpack = lambda rows: [{words[i]: value for i, value in row} for row in rows]
    spaces = {int(y): unpack(rows) for y, rows in explicit["spaces"].items()}
    images = {int(y): unpack(rows) for y, rows in explicit["images"].items()}
    checked = 0
    for y in sorted(spaces):
        for row, expected in zip(spaces[y], images[y], strict=True):
            actual = derivative(row)
            assert actual == expected
            assert not derivative(actual)
            checked += 1
        print(json.dumps(dict(stage="independent_all_native_differentials", length=y, rows=len(spaces[y]))), flush=True)
    length = sorted(spaces)[1]
    cycle = {decode(word): Fraction(value) for value, word in certificate["cycle"]}
    detector = {decode(word): Fraction(value) for value, word in certificate["detector"]}
    actual_derivative = derivative(cycle)
    score = lambda row: sum(value * row.get(word, 0) for word, value in detector.items())
    assert score(actual_derivative) == 1
    for row in certificate["source_relations"]:
        assert sum(Fraction(c) * score(images[length][i]) for i, c in row) == 0
    assert all(score(derivative(row)) == 0 for row in images[length - 1])
    denominator = math.lcm(*(value.denominator for value in actual_derivative.values()))
    integer = {word: int(value * denominator) for word, value in actual_derivative.items()}
    frame = frames["frames"][str(length + 1)]
    alphabet = [(a, b, tuple(theta)) for a, b, theta in frames["alphabets"][str(length + 1)]]
    # This bounds every multiplication before any rational coefficient is used.
    raw_word_bound = math.factorial(frame["degree"]) * (4 * frames["rank"]) ** (length + 1)
    assert raw_word_bound < 2 ** 63
    count = 0
    for points, seed, selected in frame["samples"]:
        evaluator = IntegerFrame(frames["rank"], points, frame["degree"], alphabet, seed, frames["generator_base_prime"])
        values = evaluator.evaluate_polynomial(integer)
        assert not any(values[j] for j in selected)
        count += len(selected)
        print(json.dumps(dict(stage="independent_integer_closure", checked_coordinates=count,
                              total=frame["character_dimension"])), flush=True)
    assert count == frame["character_dimension"]
    receipt = dict(passed=True, independent_native_differential_rows=checked,
                   independent_nilpotence_rows=checked, complete_target_integer_coordinates=count,
                   exact_relation_annihilation_equations=len(certificate["source_relations"]),
                   exact_boundary_annihilation_equations=len(images[length - 1]), detector_pairing="1",
                   imports_construction_code=False, imports_native_differential=False,
                   imports_native_frame_or_wedge_table=False, integer_overflow_excluded=True,
                   per_word_absolute_bound=raw_word_bound, wall_ns=time.monotonic_ns() - started,
                   hashes={name: hashlib.sha256((args.work / name).read_bytes()).hexdigest()
                           for name in ("spaces.json.gz", "certificate.json.gz", "frames.json.gz")})
    (args.work / "independent_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
