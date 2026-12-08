"""Finite-colour multitrace coordinates from the polynomial entries of traceless matrices."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product

from flint import fmpq_mat


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i, j]) for i in range(rank)]


def strings(matrix):
    return [[str(v) for v in row] for row in matrix.tolist()]


def as_word(value):
    return tuple(tuple((a, b, tuple(s)) for a, b, s in tr) for tr in value)


def multiply(left, right, odd):
    result = defaultdict(int)
    for a, u in left.items():
        for b, v in right.items():
            if odd.intersection(a, b):
                continue
            parity = sum(i > j for i in a if i in odd for j in b if j in odd)
            result[tuple(sorted(a+b))] += (-1 if parity % 2 else 1)*u*v
    return {m: n for m, n in result.items() if n}


def trace_coordinates(group, content, words):
    from fortuity.full.letters import is_ferm
    letters = sorted(set(content))
    width = group*group-1
    first = {l: i*width for i, l in enumerate(letters)}
    odd = {first[l]+i for l in letters if is_ferm(l) for i in range(width)}

    @lru_cache(None)
    def trace(tr):
        out = defaultdict(int)
        for route in product(range(group), repeat=len(tr)):
            entries = []
            for l, i, j in zip(tr, route, route[1:]+route[:1], strict=True):
                if i == j == group-1:
                    entries.append([(first[l]+k*(group+1), -1) for k in range(group-1)])
                else:
                    entries.append([(first[l]+i*group+j, 1)])
            for selection in product(*entries):
                labels = tuple(x for x, _ in selection)
                fermions = tuple(x for x in labels if x in odd)
                if len(fermions) != len(set(fermions)):
                    continue
                sign = sum(i > j for k, i in enumerate(fermions) for j in fermions[k+1:])
                sign += sum(c < 0 for _, c in selection)
                out[tuple(sorted(labels))] += -1 if sign % 2 else 1
        return {m: n for m,n in out.items() if n}

    polys = []
    for word in words:
        poly = {(): 1}
        for tr in word:
            poly = multiply(poly, trace(tr), odd)
        polys.append(poly)
    # The Gram matrix is an exact way of comparing coefficient lists.
    # Over Q its kernel equals the space of polynomial identities.
    n = len(words)
    gram = fmpq_mat(n, n)
    for i, a in enumerate(polys):
        for j in range(i+1):
            b = polys[j]
            small, large = (a, b) if len(a) <= len(b) else (b, a)
            value = sum(u*large.get(m, 0) for m, u in small.items())
            gram[i,j] = gram[j,i] = value
    basis = pivots(gram)
    square = fmpq_mat([[gram[i,j] for j in basis] for i in basis])
    if basis:
        columns = fmpq_mat([[gram[i,j] for j in basis] for i in range(n)])
        coordinates = columns*square.inv()
        if coordinates*columns.transpose() != gram:
            raise ArithmeticError("Finite-colour relation fails the coefficient Gram check")
    else:
        coordinates = fmpq_mat(n, 0)
    return {"words":words, "basis":basis, "coordinates":strings(coordinates),
            "basis_gram_determinant":str(square.det()) if basis else "1"}


def cochain(group, mu, length):
    from fortuity.full.words import multitraces_with_letters
    from g2_full_classical_screen_v1 import contents
    if length == 0:
        families = [()] if not any(mu) else []
    else:
        families = sorted(contents(tuple(mu), length))
    sectors = []
    for content in families:
        words = sorted(multitraces_with_letters(content, length)) if content else [()]
        if words:
            sector = trace_coordinates(group, content, words)
            sector["content"] = content
            sectors.append(sector)
    return {"charge":mu, "length":length, "sectors":sectors,
            "formal":sum(len(s["words"]) for s in sectors),
            "dimension":sum(len(s["basis"]) for s in sectors)}


class Space:
    def __init__(self, packet):
        self.all_words = []
        self.basis = []
        self.finite = {}
        for s in packet["sectors"]:
            words = [as_word(word) for word in s["words"]]
            self.all_words.extend(words)
            offset = len(self.basis)
            self.basis.extend(words[i] for i in s["basis"])
            for word, vector in zip(words, s["coordinates"], strict=True):
                self.finite[word] = [(offset+j, Fraction(v)) for j,v in enumerate(vector) if Fraction(v)]
        self.index = {w:i for i,w in enumerate(self.all_words)}
        if len(self.index) != len(self.all_words):
            raise ArithmeticError("Repeated formal word")

    def quotient(self):
        matrix = fmpq_mat(len(self.basis), len(self.all_words))
        for j, w in enumerate(self.all_words):
            for i, c in self.finite[w]:
                matrix[i,j] = str(c)
        return matrix
