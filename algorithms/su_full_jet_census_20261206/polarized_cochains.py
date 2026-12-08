"""Cochain characters on a single Taylor diagram or a rotation highest weight."""
from collections import Counter
from functools import cache
from math import factorial, prod

from cochain_dimensions import colour_traces, cycle_subsets
from degree_eleven_rotations import rotation_character
from review_cochain_dimensions import permutations_by_type
from schur_characters import partitions


@cache
def equivariant_surjections(slots, letters):
    """Count onto maps intertwining the two given permutations."""
    return sum(coefficient * prod(sum(k for k in kept if d % k == 0) for d in slots)
               for kept, coefficient in cycle_subsets(letters))


def polarized_column(n, shape, length, colour, character):
    degree = sum(shape)
    slot_types = [(s, size * character(shape, s)) for s, size in permutations_by_type(degree).items()]
    total = Counter()
    for letters, size in permutations_by_type(length).items():
        multiplicity, remainder = divmod(
            sum(value * equivariant_surjections(s, letters) for s, value in slot_types if value),
            factorial(degree))
        if remainder:
            raise ArithmeticError("The induced slot character is not integral")
        trace, conjugated = colour(n, letters)
        factor = size * (-1)**(length - len(letters)) * multiplicity
        for parity in (-1, 1):
            total[parity] += factor * (trace + parity * conjugated)
    for parity in (-1, 1):
        total[parity], remainder = divmod(total[parity], 2 * factorial(length))
        if remainder or total[parity] < 0:
            raise ArithmeticError("Invalid projected cochain dimension")
    return total


def rotation_dimensions(repository, n, weight):
    degree = sum(weight)
    colour = colour_traces(repository)
    from exact_dims import character

    shapes = [s for s in partitions(degree) if len(s) < 3 or s[2] <= 3]
    types = rotation_character(weight, shapes)
    return Counter({length: sum(copies * sum(polarized_column(n, shape, length, colour, character).values())
                                for shape, copies in types.items())
                    for length in range(degree + 1)})
