"""Evaluate only the cited diagonal monomials in the independent trace coordinates."""
from array import array
from collections import Counter, defaultdict
from functools import lru_cache

import numpy as np
from flint import fmpz_mat, nmod_mat
from scipy.sparse import bmat, csc_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching


class SelectedCoefficients:
    def __init__(self, check, keys, *, compact_parents=False):
        self.check = check
        self.compact_parents = compact_parents
        bits = max(1, len(keys[0]).bit_length())
        self.units = [1 << (bits * i) for i in range(len(check.variables))]
        self.rows = {sum(self.units[i] for i in key): j for j, key in enumerate(keys)}
        if len(self.rows) != len(keys):
            raise ValueError("Distinct diagonal monomials share a coordinate")
        sites = {v: i for i, v in enumerate(check.variables)}
        self.raises = []
        for direction in (0, 1):
            table = {}
            for i, ((a,b,t), colour) in enumerate(check.variables):
                raised = a + (direction == 0), b + (direction == 1), t
                target = sites.get((raised, colour))
                if target is not None:
                    table[i] = target, raised[direction]
            self.raises.append(table)
        self.parent = lru_cache(maxsize=16 if compact_parents else 512)(self.parent)
        self.encode = lru_cache(maxsize=8192 if compact_parents else 32768)(self.encode)

    def encode(self, monomial):
        key = sum(self.units[i] for i in monomial)
        odd = sum(1 << i for i in monomial if i in self.check.odd)
        # Bit j counts, modulo two, the odd factors with index greater than j.
        crossings = 0
        for i in monomial:
            if i in self.check.odd:
                crossings ^= (1 << i) - 1
        return key, odd, crossings

    def parent(self, weight, length, parity, index):
        value = self.check.polynomial(self.check.vector(weight, length, parity, index))
        if self.compact_parents:
            self.check.evaluate.cache_clear()
            self.check.trace.cache_clear()
        return [(*self.encode(m), c) for m,c in value.items()]

    def product(self, label):
        left = self.parent(*label[:4])
        right = self.parent(*label[4:])
        coords = defaultdict(int)
        for key, odd, crossings, c in left:
            for other, odd_right, _, d in right:
                row = self.rows.get(key + other)
                if row is not None and not odd & odd_right:
                    coords[row] += -c*d if (crossings & odd_right).bit_count() % 2 else c*d
        return {i: c for i,c in coords.items() if c}

    def translation(self, label, length, parity):
        direction, index = label
        parent = self.check.predecessor(direction)
        polynomial = self.check.polynomial(self.check.vector(parent, length, parity, index))
        coords = defaultdict(int)
        for monomial, c in polynomial.items():
            key, odd, _ = self.encode(monomial)
            for i, count in Counter(monomial).items():
                j, factor = self.raises[direction][i]
                row = self.rows.get(key - self.units[i] + self.units[j])
                if row is None:
                    continue
                if i in self.check.odd:
                    if odd & (1 << j):
                        continue
                    lower, upper = sorted((i,j))
                    between = ((1 << upper) - 1) ^ ((1 << (lower + 1)) - 1)
                    if (odd & between).bit_count() % 2:
                        factor = -factor
                coords[row] += count * factor * c
        return {i: c for i,c in coords.items() if c}


def rational_rank(columns, height):
    """A nonzero modular minor and a support matching sandwich the rational rank."""
    columns = [column for column in columns if column]
    if not columns:
        return 0
    width = len(columns)
    offsets = np.zeros(width+1, dtype=np.intp)
    np.cumsum([len(col) for col in columns], out=offsets[1:])
    rows_nonzero = np.fromiter((i for col in columns for i in col), dtype=np.intc, count=int(offsets[-1]))
    support = csc_matrix((np.ones(len(rows_nonzero), dtype=np.int8), rows_nonzero, offsets),
                         shape=(height,width)).tocsr()
    graph = bmat([[None, support], [support.T, None]], format="csr")
    _, groups = connected_components(graph, directed=False)
    rows, cols = defaultdict(list), defaultdict(list)
    for i in np.flatnonzero(np.diff(support.indptr)):
        rows[groups[i]].append(i)
    for j in range(width):
        cols[groups[height+j]].append(j)
    rank = 0
    for group, vertices in rows.items():
        positions = {i:k for k,i in enumerate(vertices)}
        part = cols[group]
        pattern = support[vertices][:,part]
        upper = int(np.count_nonzero(maximum_bipartite_matching(pattern, perm_type="column") >= 0))
        mod = nmod_mat(len(vertices), len(part), 1000003)
        for k,j in enumerate(part):
            for i,c in columns[j].items():
                mod[positions[i],k] = c % 1000003
        lower = mod.rank()
        del mod
        if lower == upper:
            rank += upper
        else:
            integral = fmpz_mat(len(vertices), len(part))
            for k,j in enumerate(part):
                for i,c in columns[j].items():
                    integral[positions[i],k] = c
            exact = integral.rank()
            if not lower <= exact <= upper:
                raise ArithmeticError("Inconsistent rational rank bounds")
            rank += exact
    return rank


def sector_ranks(check, keys, basis, labels, length, parity, *, compact_parents=False):
    from review_cartan_target_ranks import sparse_block_determinant

    h = len(keys)
    positions = {label:j for j,label in enumerate(basis)}
    all_proper = all(len(label) == 8 for label in basis)
    selected = set()
    rows, columns, values = array("i"), array("i"), array("i")
    proper, translations = [], []
    functionals = SelectedCoefficients(check, keys, compact_parents=compact_parents)
    try:
        for label in labels:
            j = positions.get(label)
            if len(label) == 8:
                if all_proper and j is None:
                    continue
                coords = functionals.product(label)
                if not all_proper:
                    proper.append(coords)
            else:
                coords = functionals.translation(label, length, parity)
                translations.append(coords)
            if j is not None:
                selected.add(label)
                for i,c in coords.items():
                    residue = c % 1000003
                    if residue:
                        rows.append(i)
                        columns.append(j)
                        values.append(residue)
        if selected != set(basis):
            raise ValueError("A selected cycle is absent from the parent inventory")
    finally:
        functionals.parent.cache_clear()
        functionals.encode.cache_clear()
        for method in (check.representative, check.vector, check.sector, check.evaluate, check.trace):
            method.cache_clear()
    selected_coefficients = csr_matrix((values, (rows, columns)), shape=(h,h))
    determinant = sparse_block_determinant(selected_coefficients)
    del rows, columns, values, selected_coefficients
    return determinant, h if all_proper and determinant else rational_rank(proper,h), rational_rank(translations,h)
