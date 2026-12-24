"""Exact native Q0/Q1/Q2 actions with a proved complete excess cutoff.

This module does not enumerate any charge sector or compute dimensions.  It
acts on supplied native polynomials using the pinned public kernels.  Orders
not excluded by the universal bounds and not implemented here fail openly.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
from pathlib import Path
import sys

from native_space import native
from quantum_inputs import prepare


def charges(word):
    weight = [0] * 5
    length = 0
    for trace in word:
        assert len(trace) >= 2
        for a, b, theta in trace:
            assert a >= 0 and b >= 0 and tuple(sorted(set(theta))) == theta
            assert all(0 <= i < 3 for i in theta)
            assert a + b + len(theta) >= 1, 'Undifferentiated gauge ghost excluded'
            length += 1
            weight[0] += a
            weight[1] += b
            for i in theta:
                weight[2 + i] += 1
    return tuple(weight), length


def shifted(weight, length, order):
    """Pinned native Q_order target: no rescaling or grading convention."""
    assert order >= 0
    return (weight[0] + order, weight[1] + order,
            *(value - order for value in weight[2:])), length + 1 - order


def bare_order_bound(weight, length):
    """Every relative letter has total Taylor degree at least one.

    The r+1 contracted letters have at most r+1+excess total slots, whereas
    the fan needs 3r odd slots.  Also each individual flavour is consumed r
    times.  Both statements hold for every cochain and all finite relations.
    """
    excess = sum(weight) - length
    assert excess >= 0
    return max(0, min(min(weight[2:]), (excess + 1) // 2))


def correction_profile(weight, length, order):
    """Profile of O_order in a fixed-charge perturbative completion."""
    target, out_length = shifted(weight, length, order)
    return target, out_length - 1


class NativeQuantum:
    def __init__(self, rank, workdir, kernel_source=None):
        assert isinstance(rank, int) and rank >= 2
        self.rank = rank
        self.copied_kernel_root = Path(workdir).resolve() / 'quantum-public-code'
        self.inputs = prepare(self.copied_kernel_root, kernel_source)
        # In a bounded run, executable definitions stay in the authenticated
        # read-only input tree.  Work copies are certificate artifacts only.
        self.kernel_root = (Path(kernel_source).resolve() if kernel_source is not None
                            else self.copied_kernel_root)
        sys.path.insert(0, str(self.kernel_root))
        self.loaded_inputs = []
        for name in ('q1_sp', 'q1d_sp_exact', 'q2d_sp_exact'):
            if name in sys.modules:
                # Several independently fresh controls may share a process.
                # Reuse only byte-identical immutable definitions, and record
                # their actual execution path rather than pretending reload.
                assert Path(sys.modules[name].__file__).read_bytes() == (self.kernel_root / (name + '.py')).read_bytes()
            module = import_module(name)
            actual = Path(module.__file__).resolve()
            assert actual.read_bytes() == (self.kernel_root / (name + '.py')).read_bytes()
            self.loaded_inputs.append({'name': name, 'actual_path': str(actual),
                                       'sha256': sha256(actual.read_bytes()).hexdigest()})
        self.operators = {1: sys.modules['q1d_sp_exact'].Q1d_multi,
                          2: sys.modules['q2d_sp_exact'].Q2d_multi}
        self.calls = Counter()

    @lru_cache(maxsize=20000)
    def word(self, word, order):
        weight, length = charges(word)
        if order == 0:
            result = native.q({word: Fraction(1)})
        else:
            if order > bare_order_bound(weight, length):
                self.calls['proved_zero'] += 1
                return ()
            if order not in self.operators:
                raise NotImplementedError(f'Native Q{order} is required; no zero is assumed')
            raw = self.operators[order](word, 2 * self.rank, 'Sp')
            result = Counter()
            for value, coefficient in raw.items():
                sign, canonical = native.canonical(value)
                if sign:
                    result[canonical] += sign * coefficient
            result = {value: Fraction(coefficient) for value, coefficient in result.items() if coefficient}
        expected = shifted(weight, length, order)
        assert all(charges(value) == expected for value in result)
        self.calls[str(order)] += 1
        return tuple(sorted(result.items()))

    def action(self, polynomial, order):
        result = Counter()
        for word, coefficient in polynomial.items():
            for value, factor in self.word(word, order):
                result[value] += coefficient * factor
        return {word: Fraction(coefficient) for word, coefficient in result.items() if coefficient}

    def identity(self, polynomial, order):
        """Coefficient of hbar^order in Q^2, with every allowed summand."""
        result = Counter()
        for first in range(order + 1):
            inner = self.action(polynomial, first)
            outer = self.action(inner, order - first)
            result.update(outer)
        return {word: coefficient for word, coefficient in result.items() if coefficient}
