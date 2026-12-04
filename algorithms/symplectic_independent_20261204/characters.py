"""Independent symplectic characters using literal Young-diagram rim strips.

No production character or cochain routines are imported. Rim strips are
enumerated as connected skew diagrams without a two-by-two square; this
does not use the production beta-number/bead formula.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial


@cache
def partitions(total, ceiling=None):
    if total == 0:
        return ((),)
    ceiling = total if ceiling is None else min(total, ceiling)
    answer = []
    for first in range(ceiling, 0, -1):
        answer.extend((first,) + tail for tail in partitions(total - first, first))
    return tuple(answer)


@cache
def strips(shape, size):
    """Every legal rim-strip deletion, checked by its actual boxes."""
    result = []
    for remainder in partitions(sum(shape) - size):
        if len(remainder) > len(shape):
            continue
        padded = remainder + (0,) * (len(shape) - len(remainder))
        if any(a > b for a, b in zip(padded, shape)):
            continue
        boxes = {(row, col) for row, (a, b) in enumerate(zip(padded, shape))
                 for col in range(a, b)}
        if not boxes:
            continue
        if any((r + 1, c) in boxes and (r, c + 1) in boxes
               and (r + 1, c + 1) in boxes for r, c in boxes):
            continue
        connected = {next(iter(boxes))}
        frontier = list(connected)
        while frontier:
            row, col = frontier.pop()
            for neighbour in ((row - 1, col), (row + 1, col),
                              (row, col - 1), (row, col + 1)):
                if neighbour in boxes and neighbour not in connected:
                    connected.add(neighbour)
                    frontier.append(neighbour)
        if connected != boxes:
            continue
        height = len({row for row, _ in boxes}) - 1
        result.append((remainder, (-1) ** height))
    return tuple(result)


@cache
def symmetric_character(shape, cycles):
    if not cycles:
        return int(not shape)
    if sum(shape) != sum(cycles):
        return 0
    return sum(sign * symmetric_character(remainder, cycles[1:])
               for remainder, sign in strips(shape, cycles[0]))


@cache
def invariant_adjoint_permutation(cycles, rank):
    """Adjoint=Sym^2 V; even-column Schur modules contain Sp invariants."""
    shapes = [tuple(value for row in half for value in (row, row))
              for half in partitions(sum(cycles)) if len(half) <= rank]
    trace = 0
    # Each adjoint cycle contributes (p_k^2+p_(2k))/2.
    for doubled in product((False, True), repeat=len(cycles)):
        fundamental_cycles = []
        for length, choice in zip(cycles, doubled):
            fundamental_cycles.extend((2 * length,) if choice else (length, length))
        fundamental_cycles.sort(reverse=True)
        trace += sum(symmetric_character(shape, tuple(fundamental_cycles))
                     for shape in shapes)
    value = Fraction(trace, 2 ** len(cycles))
    assert value.denominator == 1
    return value.numerator


@cache
def species_cycles(count, odd):
    answer = []
    for cycles in partitions(count):
        denominator = 1
        for length, multiplicity in Counter(cycles).items():
            denominator *= length ** multiplicity * factorial(multiplicity)
        sign = (-1) ** (count - len(cycles)) if odd else 1
        answer.append((cycles, Fraction(sign, denominator)))
    return tuple(answer)


@cache
def gauge_multiplicity(bosonic_counts, fermionic_counts, rank):
    terms = {(): Fraction(1)}
    for odd, counts in ((False, bosonic_counts), (True, fermionic_counts)):
        for count in counts:
            following = Counter()
            for previous, value in terms.items():
                for cycles, coefficient in species_cycles(count, odd):
                    following[tuple(sorted(previous + cycles, reverse=True))] += value * coefficient
            terms = {key: value for key, value in following.items() if value}
    answer = sum(value * invariant_adjoint_permutation(cycles, rank)
                 for cycles, value in terms.items())
    assert answer.denominator == 1 and answer >= 0
    return int(answer)


@cache
def content_patterns(a, b, scalar_count, ghost_count):
    if min(a, b, scalar_count, ghost_count) < 0:
        return ()
    alphabet = [(False, x, y) for x in range(a + 1) for y in range(b + 1)]
    alphabet += [(True, x, y) for x in range(a + 1) for y in range(b + 1) if x + y]

    @cache
    def visit(index, plus, minus, scalars, ghosts):
        if min(plus, minus, scalars, ghosts) < 0 or plus + minus < ghosts:
            return ()
        if index == len(alphabet):
            return ((((), ()), 1),) if not (plus or minus or scalars or ghosts) else ()
        odd, x, y = alphabet[index]
        count_bound = ghosts if odd else scalars
        if x:
            count_bound = min(count_bound, plus // x)
        if y:
            count_bound = min(count_bound, minus // y)
        answer = Counter()
        for count in range(count_bound + 1):
            for (bosonic, fermionic), multiplicity in visit(
                    index + 1, plus - count * x, minus - count * y,
                    scalars - (0 if odd else count), ghosts - (count if odd else 0)):
                if count:
                    if odd:
                        fermionic = tuple(sorted(fermionic + (count,), reverse=True))
                    else:
                        bosonic = tuple(sorted(bosonic + (count,), reverse=True))
                answer[bosonic, fermionic] += multiplicity
        return tuple(answer.items())

    return visit(0, a, b, scalar_count, ghost_count)


def dimension(rank, weight, length):
    assert weight[3:] == (0, 0), 'This checker covers the single-flavour highest weight.'
    values = []
    for plus, minus in ((weight[0], weight[1]), (weight[0] + 1, weight[1] - 1)):
        multiplicity = sum(count * gauge_multiplicity(bosonic, fermionic, rank)
                           for (bosonic, fermionic), count
                           in content_patterns(plus, minus, weight[2], length - weight[2]))
        values.append(multiplicity)
    return values[0] - values[1], values


def low_degree_controls():
    # Dimensions from the hook-length formula independently check the full
    # identity-permutation characters, including signs in all rim strips.
    checks = 0
    for size in range(1, 9):
        for shape in partitions(size):
            hooks = 1
            for row, width in enumerate(shape):
                for col in range(width):
                    hooks *= width - col + sum(shape[next_row] > col
                                               for next_row in range(row + 1, len(shape)))
            assert symmetric_character(shape, (1,) * size) == factorial(size) // hooks
            transposed = tuple(sum(width > col for width in shape) for col in range(shape[0]))
            for cycles in partitions(size):
                assert symmetric_character(transposed, cycles) == (
                    (-1) ** (size - len(cycles)) * symmetric_character(shape, cycles))
                checks += 1
    return checks
