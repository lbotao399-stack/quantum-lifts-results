"""Exact cyclic-tiling transfer for native polarized Pfaffian coefficients.

The original log expansion sums every cyclic/reversal presentation and
divides a tiling with m tiles by 2m. A cyclic tiling is seen at its m tile
boundaries; those m copies cancel that denominator. Transposition of the
skew auxiliary-colour matrix supplies the equal reversal half. Marking the
unique tile that contains position zero visits each cyclic tiling once.
The original stabilizer factor |dihedral orbit|/(2*word length) remains.
"""
from collections import Counter
from fractions import Fraction

from orthogonal_glueball_first_pair import PfaffianCoefficient
from orthogonal_glueball_second_sources import Relation, MATRICES


class CyclicRelation(Relation):
    """Same Pfaffian, catalog, marker signs and coefficients; one cyclic DP."""

    def trace(self, word):
        length = len(word)
        maximum = min(max(map(len, self.catalog)), length)
        orbit = {v[i:] + v[:i] for v in (word, word[::-1]) for i in range(length)}
        factor = Fraction(len(orbit), 2 * length)
        if maximum == 1 and self.mask == 63 and self.used == 0:
            # All paths are single letters and all six ghost directions
            # occur: the same transfer reduces to the native 2x2 auxiliary
            # matrix product, with a fixed number of tiles equal to length.
            return {(mask, weight, 0): factor * (-1) ** (length + 1) * value
                    for (mask, weight), value in self.project.aux_trace(word).items() if value}
        total = Counter()
        # A marked tile starts d letters before position zero and contains it.
        for d in range(maximum):
            raw = word[-d:] + word[:-d] if d else word
            odd_tail = sum(i >= 3 for i in word[-d:]) if d else 0
            odd_rest = sum(i >= 3 for i in word) - odd_tail
            orientation = (-1) ** (odd_tail * odd_rest)
            states = [Counter() for _ in range(length + 1)]
            for size in range(d + 1, maximum + 1):
                for b, mask, weight, used, c in self.catalog.get(raw[:size], ()):
                    if weight not in self.project.divisors:
                        continue
                    for start, end, a in MATRICES[b]:
                        states[size][start, end, mask, weight, used] += orientation * c * a
            for offset in range(1, length):
                if not states[offset]:
                    continue
                for size in range(1, min(maximum, length - offset) + 1):
                    for b, mask, weight, used, c in self.catalog.get(raw[offset:offset + size], ()):
                        for (start, end, m, x, z), value in states[offset].items():
                            if not value:
                                continue
                            match = self.compatible((m, x, z), (mask, weight, used))
                            if match:
                                (new_mask, new_weight, new_used), sign = match
                                for left, right, a in MATRICES[b]:
                                    if left == end:
                                        # First tile has sign +; each subsequent
                                        # tile supplies one minus from log(1+A).
                                        states[offset + size][start, right, new_mask, new_weight, new_used] -= value * a * c * sign
                states[offset].clear()
            for (start, end, mask, weight, used), value in states[length].items():
                if start == end and value:
                    total[mask, weight, used] += value
        return {key: factor * value for key, value in total.items() if value}

    def clear(self):
        super().clear()
        self.project.aux_trace.cache_clear()


def source_relation():
    relation = CyclicRelation(6, {'pattern': (), 'indices': (),
                                  'plus': (0, 1, 2), 'minus': (0, 1, 2)})
    relation.project = PfaffianCoefficient(3, 0)
    relation.pf_degree = 15
    return relation


def evaluate_correction(args):
    from terminal_commutators import words
    spec, dual, colours, power = args
    relation = CyclicRelation(power, spec)
    assert relation.pf_degree > colours
    cartan = [str(relation.cartan(v)) for v in words((power - 2, power - 2, 2, 2, 2))]
    score = sum(Fraction(c) * relation.coefficient(tuple(tuple(t) for t in w)) for w, c in dual)
    relation.clear()
    return {'spec': spec, 'pfaffian_degree': relation.pf_degree,
            'cartan': cartan, 'second_score': str(score)}
