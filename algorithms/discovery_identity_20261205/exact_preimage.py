"""Exact sparse primitives, with full coefficient verification.

The integer row operations keep a small expression DAG instead of expanding
every pivot in the original source basis.  Only a requested primitive is
back-substituted.  An unfinished search is unknown, never a nonexistence proof.
The input and output cochains retain their original coefficients.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
import math
import operator
import time


class Unresolved(RuntimeError):
    pass


def rational(value):
    if isinstance(value, Fraction):
        return value
    return Fraction(operator.index(value))


class ExactRowSpan:
    """An exact row span and checked preimages in the supplied source rows."""

    def __init__(self, *, bit_limit=16384, operation_limit=5000000):
        self.bit_limit = operator.index(bit_limit)
        self.operation_limit = operator.index(operation_limit)
        if self.bit_limit < 1 or self.operation_limit < 1:
            raise ValueError('Positive resource limits are required')
        self.coordinate_ids = {}
        self.pivots = {}
        self.nodes = []
        self.sources = {}
        self.operations = 0
        self.maximum_bits = 0

    def _node(self, kind, data):
        self.nodes.append((kind, data))
        return len(self.nodes) - 1

    def _input(self, row, label, source):
        values = {}
        for key, value in row.items():
            value = rational(value)
            if value:
                coordinate = self.coordinate_ids.setdefault(key, len(self.coordinate_ids))
                values[coordinate] = value
        node = self._node('source' if source else 'target', label)
        denominator = math.lcm(*(v.denominator for v in values.values()))
        integer = {key: int(value * denominator) for key, value in values.items()}
        divisor = math.gcd(*integer.values()) if integer else 1
        if integer and integer[min(integer)] < 0:
            divisor = -divisor
        integer = {key: value // divisor for key, value in integer.items()}
        scale = Fraction(denominator, divisor)
        if scale != 1:
            node = self._node('linear', ((node, scale),))
        return integer, node

    def _reduce(self, row, node):
        while row:
            key = min(row)
            if key not in self.pivots:
                break
            other, previous = self.pivots[key]
            divisor = math.gcd(row[key], other[key])
            left, right = other[key] // divisor, row[key] // divisor
            changed = {k: left * value for k, value in row.items()}
            for k, value in other.items():
                changed[k] = changed.get(k, 0) - right * value
            changed = {k: value for k, value in changed.items() if value}
            content = math.gcd(*changed.values()) if changed else 1
            if changed and changed[min(changed)] < 0:
                content = -content
            row = {k: value // content for k, value in changed.items()}
            node = self._node('linear', ((node, Fraction(left, content)),
                                         (previous, Fraction(-right, content))))
            self.operations += len(other) + len(changed)
            self.maximum_bits = max(self.maximum_bits,
                                    max((abs(v).bit_length() for v in row.values()), default=0))
            if self.maximum_bits > self.bit_limit or self.operations > self.operation_limit:
                raise Unresolved('Exact primitive elimination reached its declared resource limit')
        return row, node

    def add(self, row, label):
        if label in self.sources:
            raise ValueError('Source labels must be unique')
        self.sources[label] = {key: rational(value) for key, value in row.items() if rational(value)}
        reduced, node = self._reduce(*self._input(row, label, True))
        if not reduced:
            return False
        self.pivots[min(reduced)] = (reduced, node)
        return True

    def solve(self, target):
        reduced, node = self._reduce(*self._input(target, None, False))
        if reduced:
            return {'status': 'unresolved', 'rank': len(self.pivots),
                    'nonzero_exact_residual_coordinates': len(reduced)}
        coefficients, target_coefficient = Counter(), Fraction(0)
        weights = {node: Fraction(1)}
        for index in range(node, -1, -1):
            weight = weights.pop(index, 0)
            if not weight:
                continue
            kind, data = self.nodes[index]
            if kind == 'source':
                coefficients[data] += weight
            elif kind == 'target':
                target_coefficient += weight
            else:
                for parent, factor in data:
                    weights[parent] = weights.get(parent, 0) + weight * factor
        if not target_coefficient:
            raise AssertionError('Elimination lost the nonzero target coefficient')
        coefficients = {label: -value / target_coefficient
                        for label, value in coefficients.items() if value}
        check = Counter()
        for label, factor in coefficients.items():
            for key, value in self.sources[label].items():
                check[key] += factor * value
        for key, value in target.items():
            check[key] -= rational(value)
        if any(check.values()):
            raise AssertionError('Exact primitive failed its full coefficient replay')
        return {'status': 'exact-preimage', 'coefficients': coefficients,
                'rank': len(self.pivots), 'original_source_rows': len(self.sources),
                'expression_nodes': len(self.nodes), 'integer_update_operations': self.operations,
                'maximum_intermediate_coefficient_bits': self.maximum_bits,
                'full_coefficient_residual_zero': True}


def predecessors(word, canonical):
    """All cyclic adjacent merges that can occur before the native Q0 split."""
    result = set()
    for trace_index, trace in enumerate(word):
        if len(trace) < 3:
            continue
        for position in range(len(trace)):
            rotated = trace[position:] + trace[:position]
            left, right = rotated[:2]
            if set(left[2]).intersection(right[2]):
                continue
            merged = (left[0] + right[0], left[1] + right[1],
                      tuple(sorted(left[2] + right[2])))
            changed = word[:trace_index] + ((merged,) + rotated[2:],) + word[trace_index + 1:]
            sign, value = canonical(changed)
            if sign:
                result.add(value)
    return result


def native_preimage(target, native, *, max_rounds=8, max_sources=100000,
                    wall_limit=600, bit_limit=16384, operation_limit=5000000):
    """Find a primitive from support closure, with exact full-map verification.

    Each search round merges all new target words, applies the literal Q0 to
    the resulting native source words and admits every produced coordinate.
    No truncation is promoted to a complete image or a nonexistence claim.
    A found primitive is valid independently of whether support closure ended.
    """
    started = time.monotonic_ns()
    if any(native.q(target).values()):
        raise ValueError('The requested native primitive target must be Q0 closed')
    span = ExactRowSpan(bit_limit=bit_limit, operation_limit=operation_limit)
    sources, visited, frontier = [], set(), set(target)
    attempts = []
    for round_index in range(operator.index(max_rounds)):
        candidates = set()
        for word in sorted(frontier):
            candidates.update(predecessors(word, native.canonical))
        candidates.difference_update(visited)
        frontier = set()
        for source in sorted(candidates):
            if len(sources) >= max_sources or time.monotonic_ns() - started > wall_limit * 10**9:
                return {'status': 'unresolved', 'reason': 'declared support-search resource limit',
                        'source_words': len(sources), 'attempts': attempts}
            visited.add(source)
            image = dict(native.differential(source))
            if not image:
                continue
            sources.append(source)
            span.add(image, len(sources) - 1)
            frontier.update(image)
        solved = span.solve(target)
        attempts.append({'round': round_index + 1, 'source_words': len(sources),
                         'new_image_words': len(frontier), 'rank': len(span.pivots),
                         'status': solved['status']})
        if solved['status'] == 'exact-preimage':
            primitive = {sources[label]: coefficient for label, coefficient in solved.pop('coefficients').items()}
            if native.q(primitive) != {key: rational(value) for key, value in target.items() if value}:
                raise AssertionError('Native primitive failed literal Q0 replay')
            solved.update(primitive=primitive, attempts=attempts,
                          wall_ns=time.monotonic_ns() - started,
                          source_basis_completeness_claim=False,
                          highest_weight_primitive_claim=False)
            return solved
        if not candidates:
            break
    return {'status': 'unresolved', 'reason': 'declared support-search round limit or exhausted local component',
            'attempts': attempts, 'source_words': len(sources), 'wall_ns': time.monotonic_ns() - started}
