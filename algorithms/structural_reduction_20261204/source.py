"""Generate the original determinant-cube source with exact S spectators."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod
from types import MethodType

from bootstrap import native
native()

from source_projector_native import generate, projector_from_record
from orthogonal_glueball_first_pair import PfaffianCoefficient, PHI, GHOSTS
from orthogonal_glueball_second_pair import S
from cyclic_relations import CyclicDressedRelation


def source_record(power, colours):
    if power < 6 or colours != power + 5:
        raise ValueError('Use the prospectively registered family N=p+5, p>=6.')
    # This calculation generates only the p-independent scalar invariant:
    # all1000 monomials and their complete raising equations, never a saved
    # determinant table. Its auxiliary six-ghost core is the public p6 core.
    record = generate([6, 6, 0, 0, 0], 3, 11)
    assert record['generated_singlet_dimension'] == 1
    record.update({
        'target_charges': [power, power, 0, 0, 0],
        'colours': colours,
        'ancestor_charges': [power - 3, power - 3, 3, 3, 3],
        'first_stratum_contracted_edges': power - 6,
        'additional_identical_pm_paths': power - 6,
        'pfaffian_degree': power + 9,
        'scope': 'Generated determinant-cube projector with six native single ghost markers and p-6 original mixed double paths; one candidate family, not a census of all sources.',
        'projector_scope': 'The complete scalar raising kernel is independent of p and N; no saved coefficients are supplied.'
    })
    return record


class Source:
    def __init__(self, record):
        self.record = record
        self.doubles = record['additional_identical_pm_paths']
        self.pf_degree = record['pfaffian_degree']
        projector = projector_from_record(record)
        self.native = PfaffianCoefficient(0, self.doubles)
        self.native.weights = projector.weights
        self.native.divisors = projector.divisors
        self.cyclic = CyclicDressedRelation(record['target_charges'][0],
                                           {'pattern': (), 'indices': (),
                                            'plus': (0, 1, 2), 'minus': (0, 1, 2)})
        self.cyclic.project = projector
        self.cyclic.pf_degree = self.pf_degree
        for name, bound in [('aux_trace', 1024), ('trace', 1024), ('tilings', 1024)]:
            function = getattr(PfaffianCoefficient, name).__wrapped__
            setattr(self.native, name, lru_cache(bound)(MethodType(function, self.native)))
        self.core_product = lru_cache(1024)(self.core_product)
        self.coefficient = lru_cache(8192)(self.coefficient)
        single = self.native.trace(S)
        self.bulk = single.get((0, 0, 1), 0)
        finite = {key: c for key, c in single.items() if key != (0, 0, 1)}
        assert all(x == q == 0 for m, x, q in finite)
        self.spectator_powers = [{(0, 0, 0): Fraction(1)}]
        for _ in range(3):
            self.spectator_powers.append(self.native.multiply(self.spectator_powers[-1], finite))
        assert not self.native.multiply(self.spectator_powers[-1], finite)

    def core_product(self, words):
        if not words:
            return {(0, 0, 0): Fraction(1)}
        return self.native.multiply(self.core_product(words[:-1]), self.native.trace(words[-1]))

    def coefficient(self, words):
        encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in word)
                        for word in words)
        return self.cyclic.coefficient(encoded)

    def binomial_original_coefficient(self, words):
        """Original trace-log entries with an independently grouped S power."""
        spectators = words.count(S)
        core = tuple(word for word in words if word != S)
        polynomial = self.core_product(core)
        numerator = Fraction()
        for k in range(min(spectators, 3) + 1):
            exponent = spectators - k
            if exponent > self.doubles or (exponent and not self.bulk):
                continue
            product = self.native.multiply(polynomial, self.spectator_powers[k])
            extracted = sum(c * product.get((63, x, self.doubles - exponent), 0)
                            for x, c in self.native.weights.items())
            numerator += comb(spectators, k) * self.bulk ** exponent * extracted
        multiplicity = prod(factorial(n) for n in Counter(words).values())
        # Six original odd auxiliary markers cross six odd colour letters:
        # the native global sign is(-1)^15, unchanged from the public oracle.
        return -Fraction(numerator, multiplicity)

    def literal_original_coefficient(self, words):
        """Separate uncompressed native DP, used only by decisive verification."""
        polynomial = {(0, 0, 0): Fraction(1)}
        for word in words:
            polynomial = self.native.multiply(polynomial, self.native.trace(word))
        numerator = sum(c * polynomial.get((63, x, self.doubles), 0)
                        for x, c in self.native.weights.items())
        multiplicity = prod(factorial(n) for n in Counter(words).values())
        return -Fraction(numerator, multiplicity)
