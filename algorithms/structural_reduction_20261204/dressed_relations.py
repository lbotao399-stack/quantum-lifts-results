"""Original Pfaffian coefficient, with an arbitrary number of double paths.

The 56 finite exceptional cores are the native specs(6). Every extra power
adds one identical even mixed-ghost path. Original marked core paths remain
separately marked; their factorials are not changed. This module evaluates
coefficients only. Completeness of the 56-core presentation requires the
separate SFT path-straightening proof and complete adjoint identities.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb, factorial, prod

from bootstrap import native
native()

from orthogonal_glueball_first_pair import PHI, GHOSTS, multiset_orders
from orthogonal_glueball_second_pair import S
from orthogonal_glueball_second_sources import Relation, MATRICES, odd_swaps, specs


VAC = {(0, 0, 0, 0): Fraction(1)}
ENCODED_S = tuple((PHI + GHOSTS).index(letter) for letter in S)
ORDERED_S = (1, 1, 0, 0, 0)


def core_specs():
    """Return every axis/singleton component of all eight native core types."""
    return list(specs(6))


class DressedRelation(Relation):
    def __init__(self, power, spec):
        if power < 6:
            raise ValueError('The registered family starts at power six.')
        self.doubles = power - 6
        # Existing separately marked finite paths and their exact signs.
        super().__init__(6, spec)
        self.letters += 2 * self.doubles
        self.pf_degree += self.doubles
        self.catalog = defaultdict(list, {
            word: [(b, m, x, used, 0, c) for b, m, x, used, c in entries]
            for word, entries in self.catalog.items()
        })
        # This is precisely the original unmarked mixed double path:
        # auxiliary identity times lambda_+ lambda_- - lambda_- lambda_+.
        self.catalog[3, 4].append((3, 0, 0, 0, 1, 1))
        self.catalog[4, 3].append((3, 0, 0, 0, 1, -1))
        self._literal_product = lru_cache(2048)(self._literal_product)

    def compatible(self, left, right):
        m, x, used, q = left
        n, y, marked, t = right
        if m & n or used & marked or q + t > self.doubles or x + y not in self.project.divisors:
            return None
        sign = (-1) ** sum((m >> (j + 1)).bit_count()
                           for j in range(n.bit_length()) if n & (1 << j))
        return (m | n, x + y, used | marked, q + t), sign

    def mul(self, left, right):
        result = Counter()
        for a, c in left.items():
            for b, d in right.items():
                matched = self.compatible(a, b)
                if matched:
                    key, sign = matched
                    result[key] += c * d * sign
        return {key: c for key, c in result.items() if c}

    def finish(self, polynomial):
        sign = (-1) ** (self.mask.bit_count() * (self.mask.bit_count() - 1) // 2)
        return sign * sum(polynomial.get((self.mask, x, self.used, self.doubles), 0) * c
                          for x, c in self.project.weights.items())

    def raw(self, word):
        """Ordered native one-half trace-log recurrence, retaining all tilings."""
        states = defaultdict(Counter)
        states[0].update({(0, 0, 0, 0, 0, 0, 0): 1,
                          (1, 1, 0, 0, 0, 0, 0): 1})
        maximum = max(map(len, self.catalog))
        for offset in range(len(word)):
            for size in range(1, min(maximum, len(word) - offset) + 1):
                for b, n, y, marked, t, c in self.catalog.get(word[offset:offset + size], ()):
                    for (start, end, m, x, used, q, count), value in states[offset].items():
                        if not value:
                            continue
                        matched = self.compatible((m, x, used, q), (n, y, marked, t))
                        if matched:
                            (mask, weight, complete, bulk), sign = matched
                            for i, j, a in MATRICES[b]:
                                if i == end:
                                    states[offset + size][start, j, mask, weight, complete, bulk, count + 1] += value * a * c * sign
        result = Counter()
        for (i, j, m, x, used, q, count), value in states[len(word)].items():
            if i == j and value:
                result[m, x, used, q] += Fraction((-1) ** (count + 1) * value, 2 * count)
        return {key: c for key, c in result.items() if c}

    def trace(self, word):
        from mixed_incoming import so_canon
        alphabet = PHI + GHOSTS
        result = Counter()
        for raw in {v[i:] + v[:i] for v in (word, word[::-1]) for i in range(len(word))}:
            sign, canonical = so_canon((tuple(alphabet[j] for j in raw),))
            assert canonical == (tuple(alphabet[j] for j in word),) and sign
            for key, c in self.raw(raw).items():
                result[key] += sign * c
        return {key: c for key, c in result.items() if c}

    def commuting_log(self, weight):
        word = tuple(j for j, k in enumerate(weight[2:] + weight[:2]) for _ in range(k))
        result = Counter()
        for raw in multiset_orders(word):
            sign = odd_swaps([j for j in raw if j >= 3])
            for key, c in self.raw(raw).items():
                result[key] += sign * c
        return {key: c for key, c in result.items() if c}

    def _literal_product(self, words, commuting):
        if not words:
            return VAC
        local = self.commuting_log if commuting else self.trace
        return self.mul(self._literal_product(words[:-1], commuting), local(words[-1]))

    def _product_with_spectators(self, words, commuting):
        """Exact binomial formula; no large-p fit and no source rescaling."""
        pure = ORDERED_S if commuting else ENCODED_S
        spectators = words.count(pure)
        core = tuple(word for word in words if word != pure)
        polynomial = self._literal_product(core, commuting)
        if not spectators:
            return polynomial
        local = self.commuting_log if commuting else self.trace
        single = local(pure)
        bulk = single.get((0, 0, 0, 1), 0)
        finite = {key: c for key, c in single.items() if key != (0, 0, 0, 1)}
        # At doubles=0 the bulk monomial was truncated. It cannot contribute.
        assert all(q == 0 for m, x, used, q in finite)
        assert all(x == 0 for m, x, used, q in finite)
        maximum = self.mask.bit_count() // 2 + self.used.bit_count()
        powers = VAC
        answer = Counter()
        for k in range(min(spectators, maximum) + 1):
            exponent = spectators - k
            if exponent <= self.doubles and (bulk or exponent == 0):
                factor = comb(spectators, k) * bulk ** exponent
                for (m, x, used, q), c in self.mul(polynomial, powers).items():
                    if q + exponent <= self.doubles:
                        answer[m, x, used, q + exponent] += factor * c
            powers = self.mul(powers, finite)
            if not powers:
                break
        return {key: c for key, c in answer.items() if c}

    def coefficient(self, words):
        words = tuple(tuple(word) for word in words)
        if self.closed:
            if ENCODED_S not in words:
                return Fraction()
            rows = list(words)
            rows.remove(ENCODED_S)
            words = tuple(rows)
        numerator = self.finish(self._product_with_spectators(words, False))
        return Fraction(numerator, prod(factorial(n) for n in Counter(words).values()))

    def commuting_coefficient(self, words):
        words = tuple(tuple(word) for word in words)
        sign = 1
        if self.closed:
            if ORDERED_S not in words:
                return Fraction()
            rows = list(words)
            rows.remove(ORDERED_S)
            words = tuple(rows)
            sign = -1
        numerator = sign * self.finish(self._product_with_spectators(words, True))
        return Fraction(numerator, prod(factorial(n) for n in Counter(words).values()))

    def clear(self):
        for method in (self.raw, self.product, self.block, self.site, self.trace,
                       self.commuting_log, self._literal_product):
            method.cache_clear()
