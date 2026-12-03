"""Complete ordered quotient and Cartan change with identical S spectators.

Only scalar-bearing trace factors are set-partitioned. A pure S factor
cannot share a Cartan plane with another factor containing a ghost. Its
allowed attachments to purely scalar blocks have exact falling-factorial
multiplicity. The original final block factorials and signs are unchanged.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod

from bootstrap import native
native()
from flint import fmpq_mat


PURE = (1, 1, 0, 0, 0)


def key(weight):
    return sum(weight), weight


@lru_cache(None)
def quotient_basis(weight):
    weight = tuple(weight)
    if len(weight) != 5 or min(weight) < 0:
        return ()
    generators = sorted((entry for entry in product(*(range(min(n, 1) + 1) if i < 2 else range(n + 1)
                                                      for i, n in enumerate(weight)))
                         if sum(entry) > 0 and sum(entry) % 2 == 0 and entry != PURE), key=key)
    answer = []

    def visit(remaining, start, core):
        if not any(remaining[2:]):
            if remaining[0] == remaining[1]:
                word = tuple(sorted(core + (PURE,) * remaining[0], key=key))
                answer.append(word)
            return
        for index in range(start, len(generators)):
            generator = generators[index]
            following = tuple(a - b for a, b in zip(remaining, generator))
            if min(following) < 0:
                continue
            visit(following, index + ((generator[0] + generator[1]) % 2), core + (generator,))

    visit(weight, 0, ())
    answer.sort(key=lambda word: tuple(map(key, word)))
    assert len(answer) == len(set(answer))
    return tuple(answer)


@lru_cache(None)
def core_partitions(size):
    if not size:
        return ((),)
    result = []
    for groups in core_partitions(size - 1):
        result.append(groups + ((size - 1,),))
        for index, group in enumerate(groups):
            result.append(groups[:index] + (group + (size - 1,),) + groups[index + 1:])
    return tuple(result)


def falling(number, count):
    result = 1
    for i in range(count):
        result *= number - i
    return result


def row(word, positions, weight):
    spectators = word.count(PURE)
    core = tuple(trace for trace in word if trace != PURE)
    assert len(core) <= sum(weight[2:])
    answer = [0] * len(positions)
    factor = 2 ** len(word) * (-1) ** (sum(weight) // 2)
    for partition in core_partitions(len(core)):
        blocks = [tuple(sum(core[index][axis] for index in group) for axis in range(5))
                  for group in partition]
        if any(max(block[:2]) > 1 for block in blocks):
            continue
        scalar_blocks = [i for i, block in enumerate(blocks) if not any(block[:2])]
        for count in range(min(spectators, len(scalar_blocks)) + 1):
            for attached in combinations(scalar_blocks, count):
                combined = [tuple(a + b for a, b in zip(block, PURE)) if i in attached else block
                            for i, block in enumerate(blocks)]
                combined += [PURE] * (spectators - count)
                multiplicities = Counter(combined)
                if any(n > 1 and (block[0] + block[1]) % 2
                       for block, n in multiplicities.items()):
                    continue
                order = sorted(range(len(combined)), key=lambda i: key(combined[i]))
                cells = {index: position for position, block in enumerate(order)
                         if block < len(partition) for index in partition[block]}
                labels = [2 * cells[index] + species for index, trace in enumerate(core)
                          for species in range(2) if trace[species]]
                phase = (-1) ** sum(a > b for i, a in enumerate(labels) for b in labels[i + 1:])
                target = tuple(combined[index] for index in order)
                answer[positions[target]] += (factor * phase * falling(spectators, count)
                                               * prod(factorial(n) for n in multiplicities.values()))
    assert answer[positions[word]]
    assert all(not value or len(target) <= len(word) for target, value in zip(positions, answer))
    return answer


def matrix(power):
    weight = (power - 2, power - 2, 2, 2, 2)
    basis = quotient_basis(weight)
    positions = {word: index for index, word in enumerate(basis)}
    rows = [row(word, positions, weight) for word in basis]
    result = fmpq_mat(rows)
    assert result.rank() == len(basis)
    return result
