"""Cyclic marked-tile transfer and exact distinct-plane coefficients.

The marked-tile identity is the public native solver's exact trace-log
rearrangement. This extension carries one unbounded commuting double-path
degree; it does not introduce a new field/source normalization.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations

from dressed_relations import DressedRelation, MATRICES, VAC
from orthogonal_glueball_second_sources import odd_swaps
from orthogonal_glueball_first_pair import multiset_orders


class CyclicDressedRelation(DressedRelation):
    def trace(self, word):
        length = len(word)
        maximum = min(max(map(len, self.catalog)), length)
        orbit = {v[i:] + v[:i] for v in (word, word[::-1]) for i in range(length)}
        factor = Fraction(len(orbit), 2 * length)
        total = Counter()
        for d in range(maximum):
            raw = word[-d:] + word[:-d] if d else word
            odd_tail = sum(i >= 3 for i in word[-d:]) if d else 0
            odd_rest = sum(i >= 3 for i in word) - odd_tail
            orientation = (-1) ** (odd_tail * odd_rest)
            states = [Counter() for _ in range(length + 1)]
            for size in range(d + 1, maximum + 1):
                for b, mask, weight, used, bulk, c in self.catalog.get(raw[:size], ()):
                    if weight not in self.project.divisors or bulk > self.doubles:
                        continue
                    for start, end, a in MATRICES[b]:
                        states[size][start, end, mask, weight, used, bulk] += orientation * c * a
            for offset in range(1, length):
                if not states[offset]:
                    continue
                for size in range(1, min(maximum, length - offset) + 1):
                    for b, mask, weight, used, bulk, c in self.catalog.get(raw[offset:offset + size], ()):
                        for (start, end, m, x, z, q), value in states[offset].items():
                            if not value:
                                continue
                            match = self.compatible((m, x, z, q), (mask, weight, used, bulk))
                            if match:
                                (new_mask, new_weight, new_used, new_bulk), sign = match
                                for left, right, a in MATRICES[b]:
                                    if left == end:
                                        states[offset + size][start, right, new_mask, new_weight, new_used, new_bulk] -= value * a * c * sign
                states[offset].clear()
            for (start, end, mask, weight, used, bulk), value in states[length].items():
                if start == end and value:
                    total[mask, weight, used, bulk] += value
        return {key: factor * value for key, value in total.items() if value}

    def block(self, word):
        result = Counter()
        for raw in multiset_orders(tuple(sorted(word))):
            sign = odd_swaps([j for j in raw if j >= 3])
            for b, m, x, used, bulk, c in self.catalog.get(raw, ()):
                if bulk <= self.doubles:
                    result[b, m, x, used, bulk] += sign * c * (-1) ** (len(word) // 2)
        return {key: c for key, c in result.items() if c}

    def site(self, weight):
        word = tuple(j for j, k in enumerate(weight[2:] + weight[:2]) for _ in range(k))
        if not word:
            return VAC
        result = Counter()
        for (b, m, x, used, bulk), c in self.block(word).items():
            if b == 3:
                result[m, x, used, bulk] += 2 * c
        maximum = max(map(len, self.catalog))
        for size in range(1, len(word)):
            if size > maximum or len(word) - size > maximum:
                continue
            for left in set(combinations(word, size)):
                right = list(word)
                for j in left:
                    right.remove(j)
                right = tuple(right)
                orientation = odd_swaps([j for j in left + right if j >= 3])
                for (b, m, x, used, bulk), c in self.block(left).items():
                    for (a, n, y, marked, q), d in self.block(right).items():
                        if (a == 3) != (b == 3):
                            continue
                        metric = sum(v * w for i, j, v in MATRICES[a]
                                     for l, k, w in MATRICES[b] if i == k and j == l)
                        match = self.compatible((m, x, used, bulk), (n, y, marked, q))
                        if metric and match:
                            key, sign = match
                            result[key] += Fraction(c * d * metric * sign * orientation, 2)
        return {key: c for key, c in result.items() if c}

    def product(self, items, cartan):
        if not items:
            return VAC
        last = self.commuting_log if cartan == 'ordered' else self.site if cartan else self.trace
        return self.mul(self.product(items[:-1], cartan), last(items[-1]))

    def cartan(self, sites):
        if not self.closed:
            return self.finish(self.product(sites, True))
        total = 0
        for k, weight in enumerate(sites):
            if weight[:2] == (1, 1):
                changed = sites[:k] + ((0, 0) + weight[2:],) + sites[k + 1:]
                total += 2 * self.finish(self.product(changed, True))
        return total
