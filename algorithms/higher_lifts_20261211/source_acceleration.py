"""Exact SO19 source-word reuse and complete capable-pair enumeration.

Both operations retain the original native coefficient definitions. The
source has determinant characters (5,5); its twelve renamings share exact
scalar values with the original signs. Only five native Q1 input pairs
can be nonzero in the declared one-second-jet source weight.
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache

from first_image_frame import Q1d_multi, PHI, GHOSTS
from so11_algebra import coefficient_orbit
from q1d_exact import pair_terms, _fierz
from fortuity.full.letters import is_ferm


class SourceCoefficientCache:
    def __init__(self, relation, maximum_entries=32768):
        assert relation.letters == 25 and relation.pf_degree == 23
        assert relation.doubles == 2 and relation.mask == 63 and relation.used == 0
        self.negative_stabilizer_queries = 0

        @lru_cache(maxsize=maximum_entries)
        def representative_value(word):
            encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in trace)
                            for trace in word)
            return relation.coefficient(encoded)

        @lru_cache(maxsize=maximum_entries)
        def word_value(word):
            representative, sign = coefficient_orbit(word, 5, 5)
            if not sign:
                self.negative_stabilizer_queries += 1
                return Fraction()
            return sign * representative_value(representative)

        self.coefficient = word_value
        self.representative_value = representative_value

    def statistics(self):
        def describe(cache):
            info = cache.cache_info()
            return {'hits': info.hits, 'misses': info.misses,
                    'maximum_entries': info.maxsize, 'current_entries': info.currsize}
        return {'complete_word': describe(self.coefficient),
                'signed_representative': describe(self.representative_value),
                'negative_stabilizer_queries': self.negative_stabilizer_queries}


def native_source_action(multi):
    letters = [letter for trace in multi for letter in trace]
    active = [i for i, (a, b, theta) in enumerate(letters)
              if a + b + len(theta) == 2]
    if len(active) != 1 or any(a + b + len(theta) != 1
                               for i, (a, b, theta) in enumerate(letters) if i != active[0]):
        return Q1d_multi(multi, 19, 'SO_odd')
    selected = active[0]
    a, b, theta = letters[selected]
    if a or b or len(set(theta)) != 2 or not set(theta) <= {0, 1, 2}:
        return Q1d_multi(multi, 19, 'SO_odd')
    missing = next(i for i in range(3) if i not in theta)
    partners = [i for i, letter in enumerate(letters) if letter == (0, 0, (missing,))]
    if len(letters) != 24 or len(partners) != 5:
        return Q1d_multi(multi, 19, 'SO_odd')
    # Every other pair has fewer than three total scalar slots or repeats
    # a scalar flavour. The original pair_rule is exactly zero there.
    locations = [(trace, position) for trace, word in enumerate(multi)
                 for position in range(len(word))]
    parity = [int(is_ferm(letter)) for letter in letters]
    result = defaultdict(int)
    for partner in partners:
        i, j = sorted((selected, partner))
        rule = pair_terms(letters[i], letters[j])
        exponent = parity[i] * sum(parity[k] for k in range(i))
        exponent += parity[j] * sum(parity[k] for k in range(j) if k != i)
        sign = -1 if exponent % 2 else 1
        rest = [k for k in range(len(letters)) if k not in (i, j)]
        for coefficient, left, right in rule:
            for word, orientation in _fierz(multi, locations, i, j, left, right,
                                             rest, 19, parity, 'SO_odd'):
                result[word] += coefficient * sign * orientation
    return {word: value for word, value in result.items() if value}
