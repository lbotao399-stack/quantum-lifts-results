"""Pull selected Ward coordinates back to the extremal vectors over a prime field."""
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement

import numpy as np


def transpose_rows(colour, prime, degree, weights, actions, seeds, mod, terms, selected):
    """Transpose both ghost descent and scalar differentiation, batching dual coordinates."""
    highest = {colour.weight(h): (i, h) for i, h in enumerate(colour.high[5])}
    lowest = {colour.weight(colour.low[5, j]): (j, colour.low[5, j]) for j in range(2)}
    nodes = []

    @cache
    def visit(u, v):
        left, right = colour.weight(u), colour.weight(v)
        weight = tuple(i+j for i, j in zip(left, right))
        terminal = None
        edges = defaultdict(int)
        if left in highest:
            i, h = highest[left]
            if u != h:
                return None
            if right in lowest:
                j, low = lowest[right]
                if v != low:
                    return None
                terminal = i, j
            else:
                shifted = tuple(x-y for x, y in zip(right, colour.rho2))
                denominator = 90-colour.scalar_product(right, shifted)
                if denominator <= 0:
                    return None
                for e, f, metric in colour.roots:
                    for other, x in colour.act(f, v).items():
                        edges[visit(u, other), e] += mod(2*metric*x/denominator)
        else:
            shifted = tuple(x+y for x, y in zip(left, colour.rho2))
            denominator = 90-colour.scalar_product(left, shifted)
            if denominator <= 0:
                return None
            for e, f, metric in colour.roots:
                for other, x in colour.act(e, u).items():
                    factor = 2*metric*x/denominator
                    edges[visit(other, v), f] += mod(factor)
                    for last, y in colour.act(f, v).items():
                        edges[visit(other, last), None] -= mod(factor*y)
        live = [(child, root, x % prime) for (child, root), x in edges.items()
                if child is not None and x % prime]
        if terminal is None and not live:
            return None
        nodes.append((weight, terminal, live))
        return len(nodes)-1

    final = [(visit(u, v), mod(x)) for u, v, x in terms]
    final = [(node, x) for node, x in final if node is not None and x]
    columns = len(next(iter(seeds.values())))
    if not final:
        return {word: np.zeros(columns, dtype=np.int64) for word in selected}

    def weight_of(word):
        return tuple(map(sum, zip(*(weights[k] for k in word))))

    split = degree//2
    halves = [(word, weight_of(word)) for word in combinations_with_replacement(range(26), split)]
    suffixes = defaultdict(list)
    for word in combinations_with_replacement(range(26), degree-split):
        suffixes[weight_of(word)].append(word)
    powers = np.array([32**j for j in reversed(range(degree))], dtype=np.int64)

    @cache
    def space(weight):
        words = []
        for left, w in halves:
            rest = tuple(x-y for x, y in zip(weight, w))
            words.extend(left+right for right in suffixes.get(rest, ()) if left[-1] <= right[0])
        letters = np.array(words, dtype=np.uint8).reshape(-1, degree)
        return letters, letters @ powers

    @lru_cache(384)
    def transpose_action(source, target, root):
        # For each output monomial remove one occurrence of the changed letter.
        # Its possible predecessor contributes the multiplicity in that predecessor.
        target_words, _ = space(target)
        _, source_codes = space(source)
        before, after, coefficients = [], [], []
        for original, changes in enumerate(actions[root]):
            for changed, x in changes.items():
                mask = target_words == changed
                dest = np.flatnonzero(mask.any(axis=1))
                if not len(dest):
                    continue
                words = target_words[dest].copy()
                slot = np.argmax(mask[dest], axis=1)
                words[np.arange(len(dest)), slot] = original
                coeff = (words == original).sum(axis=1) * x
                words.sort(axis=1)
                keys = words @ powers
                indices = np.searchsorted(source_codes, keys)
                if (indices == len(source_codes)).any() or not np.array_equal(source_codes[indices], keys):
                    raise ArithmeticError("A transposed root action has the wrong predecessor weight")
                before.extend(indices)
                after.extend(dest)
                coefficients.extend(coeff)
        order = np.argsort(before)
        before = np.asarray(before, dtype=np.intp)[order]
        unique, cuts = np.unique(before, return_index=True)
        return unique, cuts, np.asarray(after, dtype=np.intp)[order], np.asarray(coefficients, dtype=np.int64)[order]

    expected = {weight_of(word) for word in selected}
    if len(expected) != 1 or any(nodes[node][0] not in expected for node, _ in final):
        raise ArithmeticError("The transposed bracket leaves the selected weight")
    weight, = expected
    positions = np.searchsorted(space(weight)[1], np.asarray(selected) @ powers)
    if not np.array_equal(space(weight)[0][positions], np.asarray(selected)):
        raise ValueError("A requested dual coordinate is absent")
    answer = {}
    for start in range(0, len(selected), 4):
        batch = selected[start:start+4]
        width = len(batch)
        active = {}
        out = np.zeros((width, columns), dtype=np.int64)
        for node, x in final:
            if node not in active:
                active[node] = np.zeros((len(space(weight)[0]), width), dtype=np.int64)
            active[node][positions[start:start+width], np.arange(width)] += x
        for k in reversed(range(len(nodes))):
            dual = active.pop(k, None)
            if dual is None:
                continue
            w, terminal, edges = nodes[k]
            dual %= prime
            if terminal is not None:
                i, j = terminal
                for idx in np.flatnonzero(dual.any(axis=1)):
                    seed = seeds.get((i, j, tuple(space(w)[0][idx])))
                    if seed is not None:
                        out += dual[idx, :, None] * seed
            for child, root, multiplier in edges:
                source = nodes[child][0]
                if child not in active:
                    active[child] = np.zeros((len(space(source)[0]), width), dtype=np.int64)
                previous = active[child]
                if root is None:
                    if w != source:
                        raise ArithmeticError("An identity edge changed the weight")
                    previous += multiplier*dual
                else:
                    indices, cuts, dest, coeff = transpose_action(source, w, root)
                    if len(cuts):
                        previous[indices] += multiplier*np.add.reduceat(coeff[:, None]*dual[dest], cuts, axis=0)
        answer.update(zip(batch, out % prime, strict=True))
    return answer
