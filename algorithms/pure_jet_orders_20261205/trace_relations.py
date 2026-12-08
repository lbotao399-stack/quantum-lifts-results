"""Generate finite SU trace spaces from polarized determinant identities and exact Weyl dimensions."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "charge_fibre_discovery_20261205"))
from review import multiplicity
from sparse_equations import accumulate, eliminate


def sign(order):
    return (-1)**sum(x > y for i, x in enumerate(order) for y in order[i+1:])


@cache
def cycles(p):
    visited, result = set(), []
    for i in range(len(p)):
        orbit = []
        while i not in visited:
            visited.add(i)
            orbit.append(i)
            i = p[i]
        if orbit:
            result.append(tuple(orbit))
    return tuple(result)


@cache
def alternations(length, colours):
    group = list(permutations(range(length)))
    index = {p: i for i, p in enumerate(group)}
    signs = [(p, sign(p)) for p in permutations(range(colours+1))] if length > colours else []
    relations = []
    for chosen in combinations(range(length), colours+1):
        for p in group:
            destinations = tuple(p[i] for i in chosen)
            if destinations != tuple(sorted(destinations)):
                continue
            relation = []
            current = list(p)
            for order, coefficient in signs:
                for k, j in enumerate(chosen):
                    current[j] = destinations[order[k]]
                relation.append((index[tuple(current)], coefficient))
            relations.append(relation)
    return group, relations


@cache
def trace_type(colours, profile):
    from su_trace_adapter_v1 import canonical_multi
    alphabet = tuple((i+1, 0, () if odd else (0,)) for i, (_, odd) in enumerate(profile))
    inputs = tuple(l for l, (m, _) in zip(alphabet, profile, strict=True) for _ in range(m))
    group, relations = alternations(len(inputs), colours)
    contractions = []
    for p in group:
        orbit = cycles(p)
        if any(len(c) == 1 for c in orbit):
            contractions.append((0, ()))
            continue
        raw = tuple(tuple(inputs[j] for j in c) for c in orbit)
        orientation, word = canonical_multi(raw)
        exterior = [j for c in orbit for j in c if not inputs[j][2]]
        contractions.append((orientation * sign(exterior), word))
    words = sorted({w for s, w in contractions if s})
    index = {w: j for j, w in enumerate(words)}
    unique = set()
    for relation in relations:
        row = {}
        for perm, c in relation:
            s, w = contractions[perm]
            if s:
                accumulate(row, index[w], c*s)
        if row:
            entries = sorted(row.items())
            direction = 1 if entries[0][1] > 0 else -1
            unique.add(tuple((j, direction*c) for j, c in entries))
    rows = [dict(r) for r in sorted(unique)]
    minor, basis, images = eliminate(rows, len(words))
    expected = multiplicity(colours, profile)
    if len(basis) != expected:
        raise ArithmeticError(f"Determinants leave {len(basis)} directions, Weyl character gives {expected}")
    coordinates = [{k: int(c.p) if c.q == 1 else Fraction(int(c.p), int(c.q)) for k, c in row.items()}
                   for row in images]
    return alphabet, words, basis, coordinates, len(minor)


class TraceSpace:
    def __init__(self, colours, weight, length):
        from fortuity.full.letters import is_ferm
        from g2_full_classical_screen_v1 import contents
        from su_trace_adapter_v1 import canonical_multi
        self.all_words, self.basis, self.finite = [], [], {}
        self.contents = 0
        if length == 0 and not any(weight):
            self.all_words = self.basis = [()]
            self.finite = {(): [(0, 1)]}
            self.contents = 1
        elif 2 <= length <= sum(weight):
            for content in sorted(contents(tuple(weight), length)):
                copies = Counter(content)
                letters = sorted(copies, key=lambda l: (copies[l], bool(is_ferm(l)), l))
                profile = tuple((copies[l], bool(is_ferm(l))) for l in letters)
                alphabet, words, basis, images, _ = trace_type(colours, profile)
                if not words:
                    continue
                self.contents += 1
                rename = dict(zip(alphabet, letters, strict=True))
                local = [canonical_multi(tuple(tuple(rename[l] for l in tr) for tr in word)) for word in words]
                if any(not s for s, _ in local):
                    raise ArithmeticError("A letter renaming violated its signed trace orbit")
                offset = len(self.basis)
                self.all_words.extend(w for _, w in local)
                self.basis.extend(local[i][1] for i in basis)
                for (s, w), coordinates in zip(local, images, strict=True):
                    self.finite[w] = [(offset+k, s*local[basis[k]][0]*c) for k, c in coordinates.items()]
        self.index = {w: j for j, w in enumerate(self.all_words)}
        if len(self.index) != len(self.all_words):
            raise ArithmeticError("Distinct trace contents or permutations produced a duplicate")
