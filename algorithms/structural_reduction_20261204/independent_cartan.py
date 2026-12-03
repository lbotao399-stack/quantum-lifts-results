"""Independent distinct-plane coefficient DP, with no set partitions."""
from functools import lru_cache
from math import factorial


PURE = (1, 1, 0, 0, 0)


def coefficient(word, target):
    spectators = word.count(PURE)
    core = tuple(trace for trace in word if trace != PURE)
    planes = tuple(weight for weight in target if any(weight[2:]))
    pure_planes = len(target) - len(planes)
    if any(weight != PURE for weight in target if not any(weight[2:])):
        return 0
    total_weight = tuple(sum(trace[i] for trace in word) for i in range(5))
    if total_weight != tuple(sum(trace[i] for trace in target) for i in range(5)):
        return 0

    @lru_cache(None)
    def place(position, remaining):
        if position == len(core):
            if any(weight not in ((0, 0, 0, 0, 0), PURE) for weight in remaining):
                return 0
            return int(pure_planes + remaining.count(PURE) == spectators)
        trace = core[position]
        occupied = [2 * j + species for j, (original, current) in enumerate(zip(planes, remaining))
                    for species in range(2) if original[species] - current[species]]
        total = 0
        for j, available in enumerate(remaining):
            following = tuple(a - b for a, b in zip(available, trace))
            if min(following) < 0:
                continue
            labels = [2 * j + species for species in range(2) if trace[species]]
            phase = (-1) ** sum(a > b for a in occupied for b in labels)
            total += phase * place(position + 1, remaining[:j] + (following,) + remaining[j + 1:])
        return total

    return (2 ** len(word) * (-1) ** (sum(total_weight) // 2)
            * factorial(spectators) * place(0, planes))


def verify_matrix(basis, rows):
    if len(rows) != len(basis) or any(len(row) != len(basis) for row in rows):
        raise ValueError('Incomplete Cartan change matrix')
    for i, word in enumerate(basis):
        for j, target in enumerate(basis):
            actual = coefficient(word, target)
            if actual != int(rows[i][j]):
                raise ArithmeticError(('independent_distinct_plane_coefficient', i, j, actual, rows[i][j]))
    return len(basis) * len(basis)
