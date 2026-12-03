"""Exact tensor-natural reversal and complete commuting-quotient restriction.

The native modules must be imported from the explicitly pinned source tree.
There are no archived answer vectors, selected relation rows or rank tables.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations


def _native():
    import mixed_incoming as traces
    from fortuity.full.letters import Q_letter, is_ferm
    return traces, Q_letter, is_ferm


def raw_reversal_primitive(word, index):
    """Reverse one specified odd trace; Q0 of the result is the input word."""
    traces, Q_letter, is_ferm = _native()
    assert len(word[index]) % 2
    assert all(a + b + len(theta) == 1 for tr in word for a, b, theta in tr)
    active = list(word[index])
    previous = sum(is_ferm(x) for tr in word[:index] for x in tr)
    permutation = 1
    result = Counter()
    for end in range(len(active) - 1, 0, -1):
        for i in range(end):
            x, y = active[i:i + 2]
            swap = -1 if is_ferm(x) and is_ferm(y) else 1
            if x != y or swap == -1:
                jet = x[0] + y[0], x[1] + y[1], tuple(sorted(x[2] + y[2]))
                coefficients = Counter()
                for value, left, right in Q_letter(jet):
                    coefficients[left, right] += value
                expected = Counter({(x, y): 1})
                expected[y, x] -= swap
                factor = Fraction(expected[x, y], coefficients[x, y])
                assert all(factor * coefficients[k] == expected[k]
                           for k in coefficients.keys() | expected.keys())
                sign = (-1) ** (previous + sum(map(is_ferm, active[:i])))
                replacement = tuple(active[:i] + [jet] + active[i + 2:])
                orientation, term = traces.so_canon(word[:index] + (replacement,) + word[index + 1:])
                if orientation:
                    result[term] += Fraction(orientation * permutation * sign, 2) * factor
            active[i], active[i + 1] = y, x
            permutation *= swap
    return {w: c for w, c in result.items() if c}


@lru_cache(8192)
def natural_primitive(word):
    """A tensor-natural homotopy on the entire odd-trace ideal.

    Full dihedral presentations are retained, including stabilizer
    multiplicities. Division by 2*length and the number of odd factors is
    part of the operator definition, not a rescaling of a computed source.
    """
    traces, _, _ = _native()
    indices = [i for i, tr in enumerate(word) if len(tr) % 2]
    if not indices:
        raise ValueError('An odd trace factor is required')
    result = Counter()
    for i in indices:
        trace = word[i]
        for presentation in (trace, trace[::-1]):
            for cut in range(len(trace)):
                oriented = presentation[cut:] + presentation[:cut]
                sign, canonical = traces.so_canon((oriented,))
                assert sign and canonical == (trace,)
                raw = word[:i] + (oriented,) + word[i + 1:]
                for v, c in raw_reversal_primitive(raw, i).items():
                    result[v] += Fraction(sign, 2 * len(trace) * len(indices)) * c
    return {w: c for w, c in result.items() if c}


@lru_cache(65536)
def inverse_natural_trace(trace):
    """Invert all reversal-bubble merges, before selecting a cyclic cut.

    Each distinct raw original word and pair of merged positions is visited
    once. Averaging over repeated dihedral presentations therefore uses the
    number of distinct presentations in the coefficient-level transpose.
    """
    _, Q_letter, is_ferm = _native()
    locations = [i for i, (a, b, theta) in enumerate(trace) if a + b + len(theta) == 2]
    if len(locations) != 1:
        return ()
    out = Counter()
    visited = set()
    for oriented in {v[k:] + v[:k] for v in (trace, trace[::-1]) for k in range(len(trace))}:
        pos = next(i for i, (a, b, theta) in enumerate(oriented) if a + b + len(theta) == 2)
        jet = oriented[pos]
        for q_coefficient, x, y in Q_letter(jet):
            assert x[0] + x[1] + len(x[2]) == y[0] + y[1] + len(y[2]) == 1
            swap = -1 if is_ferm(x) and is_ferm(y) else 1
            expected = 2 if x == y and swap == -1 else 1
            factor = Fraction(expected, q_coefficient)
            middle, tail = oriented[:pos], oriented[pos + 1:]
            for last in range(len(tail) + 1):
                end, prefix = tail[:last], tail[last:][::-1]
                original = prefix + (x,) + middle + (y,) + end
                i, j = len(prefix), len(prefix) + 1 + len(middle)
                key = original, i, j
                if key in visited:
                    continue
                visited.add(key)
                indices = [*range(i + 1, j), i, j, *range(j + 1, len(original)), *range(i - 1, -1, -1)]
                odd = [z for z in indices if is_ferm(original[z])]
                koszul = sum(z > t for k, z in enumerate(odd) for t in odd[k + 1:])
                koszul += sum(map(is_ferm, middle))
                orbit = {v[k:] + v[:k] for v in (original, original[::-1]) for k in range(len(original))}
                out[original, oriented] += factor * Fraction((-1) ** koszul, 2 * len(orbit))
    return tuple((original, merged, c) for (original, merged), c in out.items() if c)


@lru_cache(65536)
def natural_leading_terms(parent):
    """Exact transpose of natural_primitive for an arbitrary second-jet parent."""
    traces, _, is_ferm = _native()
    locations = [(i, j) for i, tr in enumerate(parent) for j, (a, b, theta) in enumerate(tr)
                 if a + b + len(theta) == 2]
    if len(locations) != 1 or any(a + b + len(theta) > 2 for tr in parent for a, b, theta in tr):
        return {}
    active = locations[0][0]
    if len(parent[active]) % 2:
        return {}
    spectators = parent[:active] + parent[active + 1:]
    odd_count = 1 + sum(len(tr) % 2 for tr in spectators)
    previous = (-1) ** sum(is_ferm(x) for tr in spectators for x in tr)
    result = Counter()
    for original, merged, c in inverse_natural_trace(parent[active]):
        source_sign, source = traces.so_canon(spectators + (original,))
        if not source_sign:
            continue
        _, single = traces.so_canon((original,))
        assert len(single) == 1
        # The forward operator sums over factor positions. Identical even
        # trace factors give equal contributions, while the inverse parent
        # has only one second-jet factor and visits their common source once.
        # Repeated odd-parity factors were already rejected by so_canon.
        multiplicity = source.count(single[0])
        parent_sign, term = traces.so_canon(spectators + (merged,))
        if parent_sign:
            assert term == parent
            result[source] += Fraction(previous * source_sign * parent_sign * multiplicity, odd_count) * c
    return {w: c for w, c in result.items() if c}


def coefficient_orbit(word, scalar_determinant_degree=3, dotted_determinant_degree=3):
    """Return a representative and its exact determinant-covariant sign.

    If c denotes any coefficient vector with the registered covariance,
    c[word] = returned_sign * c[representative]. A negative stabilizer is
    returned as sign zero. All twelve transformations are inspected.
    """
    traces, _, _ = _native()
    presentations = {}
    for perm in permutations(range(3)):
        scalar_sign = (-1) ** (scalar_determinant_degree *
                              sum(x > y for i, x in enumerate(perm) for y in perm[i + 1:]))
        for swap in (0, 1):
            sign = scalar_sign * (-1) ** (dotted_determinant_degree * swap)
            changed = []
            for trace in word:
                new_trace = []
                for a, b, theta in trace:
                    renamed = tuple(perm[i] for i in theta)
                    sign *= (-1) ** sum(x > y for i, x in enumerate(renamed) for y in renamed[i + 1:])
                    new_trace.append((b, a, tuple(sorted(renamed))) if swap
                                     else (a, b, tuple(sorted(renamed))))
                changed.append(tuple(new_trace))
            orientation, canonical = traces.so_canon(tuple(changed))
            if not orientation:
                return word, 0
            coefficient_sign = orientation * sign
            if canonical in presentations and presentations[canonical] != coefficient_sign:
                return min(presentations), 0
            presentations[canonical] = coefficient_sign
    representative = min(presentations)
    return representative, presentations[representative]


def permute_word(word, permutation, swap):
    """Native scalar permutation and dotted exchange, with every sign."""
    traces, _, _ = _native()
    sign = 1
    changed = []
    for trace in word:
        new_trace = []
        for a, b, theta in trace:
            renamed = tuple(permutation[i] for i in theta)
            sign *= (-1) ** sum(x > y for i, x in enumerate(renamed) for y in renamed[i + 1:])
            new_trace.append((b, a, tuple(sorted(renamed))) if swap
                             else (a, b, tuple(sorted(renamed))))
        changed.append(tuple(new_trace))
    orientation, canonical = traces.so_canon(tuple(changed))
    return sign * orientation, canonical


def coefficient_orbit_data(word):
    """The orbit certificate additionally records its exact transformation."""
    presentations = {}
    for permutation in permutations(range(3)):
        flavour_sign = (-1) ** sum(x > y for i, x in enumerate(permutation) for y in permutation[i + 1:])
        for swap in (0, 1):
            orientation, canonical = permute_word(word, permutation, swap)
            if not orientation:
                return word, 0, (0, 1, 2), 0
            factor = orientation * flavour_sign * (-1) ** swap
            if canonical in presentations and presentations[canonical][0] != factor:
                return min(presentations), 0, (0, 1, 2), 0
            presentations.setdefault(canonical, (factor, permutation, swap))
    representative = min(presentations)
    return representative, *presentations[representative]


def commuting_norm(parts):
    key = lambda v: (sum(v), v)
    odd = [key(v) for v in parts if (v[0] + v[1]) % 2]
    if len(set(odd)) != len(odd):
        return 0, ()
    return (-1) ** sum(v > w for i, v in enumerate(odd) for w in odd[i + 1:]), tuple(sorted(parts, key=key))


def invariant_frame(weight):
    """Construct all three raising matrices and the complete joint kernel.

    Columns of the returned kernel are normalized by their free-coordinate
    frame. No dimension, pivot coordinate or coefficient is supplied.
    """
    from flint import fmpq_mat
    from terminal_commutators import words
    basis = words(tuple(weight))
    raising, matrices, blocks = [], [], []
    for source, target in ((1, 0), (3, 2), (4, 3)):
        shifted = list(weight)
        shifted[source] -= 1
        shifted[target] += 1
        other = words(tuple(shifted))
        positions = {w: i for i, w in enumerate(other)}
        matrix = [[0] * len(basis) for _ in other]
        for col, word in enumerate(basis):
            for slot, trace in enumerate(word):
                if not trace[source] or (target < 2 and trace[target]):
                    continue
                changed = list(trace)
                changed[source] -= 1
                changed[target] += 1
                sign, result = commuting_norm(word[:slot] + (tuple(changed),) + word[slot + 1:])
                if sign:
                    matrix[positions[result]][col] += sign * trace[source]
        matrices.append(matrix)
        raising.extend(matrix)
        blocks.append({'source_slot': source, 'target_slot': target, 'weight': shifted,
                       'basis': other, 'matrix': matrix})
    reduced, rank = fmpq_mat(raising).rref()
    pivots = [next(j for j in range(len(basis)) if reduced[i, j]) for i in range(rank)]
    free = [j for j in range(len(basis)) if j not in pivots]
    kernel = fmpq_mat(len(basis), len(free))
    for k, j in enumerate(free):
        kernel[j, k] = 1
        for i, pivot in enumerate(pivots):
            kernel[pivot, k] = -reduced[i, j]
    assert fmpq_mat(raising) * kernel == fmpq_mat(len(raising), len(free))
    assert kernel.rank() == len(free)
    assert all(kernel[j, k] == int(i == k) for i, j in enumerate(free) for k in range(len(free)))
    return basis, free, kernel, blocks
