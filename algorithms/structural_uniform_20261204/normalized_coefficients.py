"""Exact spectator-polynomial extraction; no interpolation or fitted data.

The polynomial variable is the repository's existing power p. A word at an
anchor p specifies its bounded non-S core and the affine number of S factors.
The trace, commuting-trace and Cartan normalizations use respectively the
literal bulk coefficients -2, +2 and -4 of the unchanged native catalogue.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / 'structural_reduction_20261204'
sys.path.insert(0, str(FROZEN))
from bootstrap import native
native()
from flint import fmpq, fmpq_poly
from cyclic_relations import CyclicDressedRelation
from dressed_relations import ENCODED_S, ORDERED_S, VAC, core_specs
from source import source_record
from source_projector_native import projector_from_record

P = fmpq_poly([0, 1])


def rational(value):
    value = Fraction(value)
    return fmpq(value.numerator, value.denominator)


def falling(offset, count):
    answer = fmpq_poly([1])
    for j in range(count):
        answer *= P - offset - j
    return answer


def encoded(poly):
    return [str(c) for c in poly.coeffs()]


class NormalizedCoefficients:
    def __init__(self, spec=None, source=False):
        # This is a finite local-polynomial capacity, not a large-power answer.
        # A core has at most17 letters and hence at most8 double-path tiles.
        # Capacity16 retains every such coefficient before symbolic extraction.
        self.native = CyclicDressedRelation(22, spec if spec is not None else
            {'pattern': (), 'indices': (), 'plus': (0, 1, 2), 'minus': (0, 1, 2)})
        if source:
            record = source_record(6, 11)
            self.native.project = projector_from_record(record)
        self.is_source = source
        self.single = {}
        self.maximum_bulk = 0
        self.calls = 0
        self._core_product = lru_cache(2048)(self._core_product)

    def _local(self, mode):
        return {'raw': self.native.trace, 'ordered': self.native.commuting_log,
                'cartan': self.native.site}[mode]

    def _pure(self, mode):
        return ENCODED_S if mode == 'raw' else ORDERED_S

    def _prepare(self, mode):
        if mode not in self.single:
            single = self._local(mode)(self._pure(mode))
            bulk = Fraction(single.get((0, 0, 0, 1), 0))
            assert bulk == {'raw': -2, 'ordered': 2, 'cartan': -4}[mode]
            finite = {key: c for key, c in single.items()
                      if key != (0, 0, 0, 1)}
            assert all(x == q == 0 for mask, x, used, q in finite)
            powers = [VAC]
            while True:
                following = self.native.mul(powers[-1], finite)
                if not following:
                    break
                powers.append(following)
            assert len(powers) <= (4 if self.is_source else 5)
            self.single[mode] = bulk, powers
        return self.single[mode]

    def _core_product(self, words, mode):
        result = VAC
        local = self._local(mode)
        for word in words:
            result = self.native.mul(result, local(word))
        return result

    def product(self, words, anchor, mode):
        """Return q!/b^q times a trace coefficient, or b^-q Cartan value.

        Here q=p-6, b is the actual native pure-factor bulk coefficient.
        For Cartan values no divided multitrace factorial occurs.
        """
        words = tuple(tuple(w) for w in words)
        pure = self._pure(mode)
        spectators = words.count(pure)
        core = tuple(w for w in words if w != pure)
        offset = anchor - spectators  # spectator count is p-offset
        bulk, powers = self._prepare(mode)
        core_product = self._core_product(core, mode)
        denominator = prod(factorial(n) for n in Counter(core).values())
        sign = (-1) ** (self.native.mask.bit_count() * (self.native.mask.bit_count()-1)//2)
        result = fmpq_poly([])
        for k, finite_power in enumerate(powers):
            degree = offset + k - 6
            if degree < 0:
                continue  # A negative bulk degree has no local coefficient.
            complete = self.native.mul(core_product, finite_power)
            coefficient = sum(c * complete.get((self.native.mask, x,
                                self.native.used, degree), 0)
                              for x, c in self.native.project.weights.items())
            if not coefficient:
                continue
            self.maximum_bulk = max(self.maximum_bulk, degree)
            if mode == 'cartan':
                factor = falling(offset, k) / factorial(k)
                scale = Fraction(sign * coefficient) * bulk ** (-degree)
            else:
                factor = falling(6, degree)
                scale = Fraction(sign * coefficient, factorial(k) * denominator) * bulk ** (-degree)
            result += factor * rational(scale)
        self.calls += 1
        return result

    def coefficient(self, words, anchor, mode='raw'):
        words = tuple(tuple(w) for w in words)
        if not self.native.closed:
            return self.product(words, anchor, mode)
        pure = self._pure(mode)
        if mode in ('raw', 'ordered'):
            if pure not in words:
                return fmpq_poly([])
            reduced = list(words)
            reduced.remove(pure)
            return (1 if mode == 'raw' else -1) * self.product(tuple(reduced), anchor, mode)
        # Multiplication by the original canonical S on distinct Cartan planes.
        # All identical pure-plane choices are combined exactly as p-offset.
        spectators = words.count(pure)
        result = fmpq_poly([])
        if spectators:
            reduced = list(words)
            reduced.remove(pure)
            result += 2 * (P - (anchor-spectators)) * self.product(tuple(reduced), anchor, mode)
        for i, weight in enumerate(words):
            if weight == pure or weight[:2] != (1, 1):
                continue
            changed = words[:i] + ((0, 0) + weight[2:],) + words[i+1:]
            result += 2 * self.product(changed, anchor, mode)
        return result

    def clear(self):
        self._core_product.cache_clear()
        self.native.clear()

