"""Recover traceless matrix relations by antisymmetrizing N+1 defining-colour slots."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations

from flint import fmpq_mat


def sign(values):
    return (-1)**sum(a > b for i, a in enumerate(values) for b in values[i+1:])


def quotient(n, shape, words, dimension):
    from su_trace_adapter_v1 import canonical_multi

    count = len(words)
    needed = count - dimension
    if not 0 <= dimension <= count:
        raise ArithmeticError("Invalid finite invariant multiplicity")
    if not needed:
        return tuple(range(count)), [[str(int(i == j)) for j in range(count)] for i in range(count)]
    letters = [(i+1, 0, () if odd else (0,)) for i, (odd, _) in enumerate(shape)]
    labels = tuple(i for i, (_, multiplicity) in enumerate(shape) for _ in range(multiplicity))
    stable = {tuple(tuple(letters[i] for i in tr) for tr in w): j for j,w in enumerate(words)}
    size = len(labels)
    if size <= n or len(stable) != count:
        raise ArithmeticError("Unexpected relation in the stable range or repeated trace")

    @cache
    def contraction(action):
        unseen = set(range(size))
        traces, odd_order = [], []
        while unseen:
            i = min(unseen)
            if action[i] == i:
                return 0, 0
            trace = []
            while i in unseen:
                unseen.remove(i)
                label = labels[i]
                trace.append(letters[label])
                if shape[label][0]:
                    odd_order.append(i)
                i = action[i]
            traces.append(tuple(trace))
        phase, w = canonical_multi(tuple(traces))
        return (phase*sign(odd_order), stable[w]) if phase else (0, 0)

    selected, echelon = [], {}
    def keep(row):
        reduced = {i: v % 1000003 for i,v in row.items() if v % 1000003}
        while reduced:
            k = min(reduced)
            if k not in echelon:
                inverse = pow(reduced[k], -1, 1000003)
                echelon[k] = {i: x*inverse % 1000003 for i,x in reduced.items()}
                selected.append(row)
                return
            factor = reduced[k]
            for i, x in echelon[k].items():
                z = (reduced.get(i, 0)-factor*x) % 1000003
                if z:
                    reduced[i] = z
                else:
                    reduced.pop(i, None)

    def generate():
        slots = tuple(range(size))
        occurrences = [tuple(i for i in slots if labels[i] == label) for label in range(len(shape))]
        anchors = []
        for column, word in enumerate(words):
            available = [iter(group) for group in occurrences]
            action = [0]*size
            for trace in word:
                cycle = [next(available[label]) for label in trace]
                for i,j in zip(cycle, cycle[1:]+cycle[:1], strict=True):
                    action[i] = j
            anchor = tuple(action)
            phase, index = contraction(anchor)
            if not phase or index != column:
                raise ArithmeticError("A labelled permutation represents the wrong trace")
            anchors.append(anchor)

        # Any nonzero alternating row contains a surviving trace. Permuting
        # its cut images and relabelling equal occurrences changes only the
        # overall sign, so one labelled permutation per stable trace suffices.
        alternating = [(order,sign(order)) for order in permutations(range(n+1))]
        cuts = sorted(combinations(slots,n+1), key=lambda cut: -len({labels[i] for i in cut}))
        for cut in cuts:
            for anchor in anchors:
                images = [anchor[i] for i in cut]
                action = list(anchor)
                row = Counter()
                for order,phase in alternating:
                    for i,j in zip(cut,order,strict=True):
                        action[i] = images[j]
                    c,column = contraction(tuple(action))
                    if c:
                        row[column] += phase*c
                keep({i:x for i,x in row.items() if x})
                if len(selected) == needed:
                    return
    generate()
    contraction.cache_clear()
    if len(selected) != needed:
        raise ArithmeticError(("Antisymmetrizers did not exhaust the rational relation dimension", n, shape, len(selected), needed))
    # Eliminate the latest columns first to retain the earliest independent traces.
    matrix = fmpq_mat([[row.get(i,0) for i in reversed(range(count))] for row in selected])
    reduced, rank = matrix.rref()
    if rank != needed:
        raise ArithmeticError("The selected integral relations lost rank over Q")
    pivots = {count-1-next(j for j in range(count) if reduced[i,j]): i for i in range(rank)}
    basis = [i for i in range(count) if i not in pivots]
    coords = [[str(-reduced[pivots[i], count-1-j] if i in pivots else int(i == j))
               for j in basis] for i in range(count)]
    return basis, coords
