"""Highest Cartan powers of the native 26-dimensional representation of F4."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import gcd, lcm, prod

import numpy as np
from flint import fmpq, fmpz_mat


CARTAN_POWERS = {"minimal-cube": 3, "minimal-fourth": 4, "minimal-fifth": 5, "minimal-sixth": 6}


def isolated_casimir(colour, weights, degree, target):
    """Certify that the requested irreducible summand is the whole Casimir eigenspace."""
    from dotted_filtration import casimir2
    from intermediate_rank import RHO, orbit

    if len(target) != 4 or any(type(x) is not int or x < 0 for x in target):
        raise ValueError("Expected four nonnegative Dynkin labels")
    coroots = []
    for e, f in zip(colour.data["raising"], colour.data["lowering"], strict=True):
        h = colour.br[e][f]
        alpha = sum(colour.weights[e][k]*x for k, x in h.items())
        coroots.append([Fraction(2*h.get(k, 0), alpha) for k in range(4)])
    characters = [Counter({(0, 0, 0, 0): 1})] + [Counter() for _ in range(degree)]
    for w in weights:
        label = [sum(x*y for x, y in zip(w, h)) for h in coroots]
        if any(x.denominator != 1 for x in label):
            raise ArithmeticError("Fractional Dynkin coordinate of the minimal representation")
        label = tuple(map(int, label))
        for n in range(1, degree+1):
            for previous, multiplicity in characters[n-1].items():
                combined = tuple(x+y for x, y in zip(previous, label))
                characters[n][combined] += multiplicity
    character = characters[degree]
    eigen = casimir2(target)
    types = {}
    for highest in character:
        if min(highest) < 0 or casimir2(highest) != eigen:
            continue
        multiplicity = sum(sign*character[tuple(x+1-y for x, y in zip(highest, wrho))]
                           for wrho, sign in orbit(RHO).items())
        if multiplicity:
            types[highest] = multiplicity
    if types != {target: 1} or eigen % 2:
        raise ValueError(f"Expected one copy of {target} at an integral Casimir, found {types}")
    return int(eigen//2)


def integer_kernel(equations, columns):
    """Triangularize sparse integral relations and check every back-substituted vector."""
    integers = []
    for entries in equations:
        scale = lcm(*(int(fmpq(x).denominator) for x in entries.values()))
        row = {j: int(x*scale) for j, x in entries.items() if x}
        if row:
            integers.append(row)

    pivots = {}
    for original in sorted(integers, key=len):
        row = original.copy()
        while row:
            col = min(row)
            if col not in pivots:
                pivots[col] = row
                break
            other = pivots[col]
            common = gcd(row[col], other[col])
            scale, multiple = other[col]//common, row[col]//common
            if scale != 1:
                row = {j: scale*x for j,x in row.items()}
            for j, x in other.items():
                value = row.get(j, 0) - multiple*x
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
            content = gcd(*row.values())
            if content > 1:
                row = {j: x//content for j,x in row.items()}

    free = [j for j in range(columns) if j not in pivots]
    vectors = []
    for k in free:
        vector = [fmpq(0) for _ in range(columns)]
        vector[k] = fmpq(1)
        for j in sorted(pivots, reverse=True):
            row = pivots[j]
            vector[j] = -sum(x*vector[i] for i,x in row.items() if i != j)/fmpq(row[j])
        scale = lcm(*(int(x.denominator) for x in vector))
        v = [int(scale*x) for x in vector]
        if any(sum(x*v[j] for j,x in row.items()) for row in integers):
            raise ArithmeticError("A rational seed violates an original relation")
        vectors.append(v)
    return vectors


def matrices(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != "49ceb60f78e9ac681a1a7c627ebb90b14dfe17e5e773214fc4cc1dd95e6cc8e0":
        raise ValueError("Expected the native F4 minimal-representation file")
    doc = json.loads(gzip.decompress(raw))
    rep = np.zeros((52,26,26), dtype=np.int64)
    for root, entries in enumerate(doc["matrices"]):
        for i,j,value in entries:
            rep[root,i,j] = int(value)
    return rep


class MinimalPower:
    def __init__(self, path, colour, degree):
        self.degree = degree
        self.colour = colour
        rep = matrices(path)
        for i in range(52):
            for j in range(i):
                bracket = sum((v*rep[k] for k,v in colour.br[i][j].items()), np.zeros((26,26),dtype=np.int64))
                if not np.array_equal(rep[i]@rep[j]-rep[j]@rep[i],bracket):
                    raise ArithmeticError("The minimal matrices do not represent the native bracket")
        if any(not np.array_equal(x,np.diag(x.diagonal())) for x in rep[:4]):
            raise ValueError("The four Cartan matrices must be diagonal")
        self.weights = [tuple(int(x[i,i]) for x in rep[:4]) for i in range(26)]
        self.letters = [[{int(i):int(m[i,j]) for i in np.flatnonzero(m[:,j])} for j in range(26)] for m in rep]
        self.split = degree//2
        self.suffixes = defaultdict(list)
        for word in combinations_with_replacement(range(26),degree-self.split):
            self.suffixes[self.weight(word)].append(word)
        self.mirror = self.weyl_element(rep)

    def weight(self, word):
        return tuple(map(sum,zip(*(self.weights[i] for i in word))))

    def words(self, weight):
        words = []
        for left in combinations_with_replacement(range(26), self.split):
            rest = tuple(a-b for a,b in zip(weight, self.weight(left), strict=True))
            words.extend(left+right for right in self.suffixes.get(rest, ()) if left[-1] <= right[0])
        return words

    @lru_cache(32768)
    def act(self, root, word):
        result = defaultdict(int)
        for p,i in enumerate(word):
            for j,value in self.letters[root][i].items():
                dest = tuple(sorted((*word[:p],j,*word[p+1:])))
                result[dest] += value
        return {k:v for k,v in result.items() if v}

    def reverse(self, word):
        chosen = [self.mirror[i] for i in word]
        return tuple(sorted(j for j,_ in chosen)),prod(sign for _,sign in chosen)

    def weyl_element(self, rep):
        # First lift the supplied adjoint Weyl element through the representation.
        # Its action on the invariant cubic resolves the scalar ambiguity.
        slots = [(i,j) for i,u in enumerate(self.weights) for j,v in enumerate(self.weights)
                 if all(a+b==0 for a,b in zip(u,v))]
        equations = []
        roots = self.colour.data["raising"] + self.colour.data["lowering"]
        for r in roots:
            dest,scale = self.colour.data["longest_weyl"][r]
            scale = Fraction(scale)
            cols = []
            for i,j in slots:
                value = np.zeros((26,26),dtype=np.int64)
                value[i,:] += scale.denominator*rep[r,j,:]
                value[:,j] -= scale.numerator*rep[dest,:,i]
                cols.append(value.ravel())
            equations.extend(row.tolist() for row in np.asarray(cols).T if np.any(row))
        kernel, count = fmpz_mat(equations).nullspace()
        if count!=1:
            raise ArithmeticError("The native Weyl intertwiner must span one line")
        entries = [int(kernel[i,0]) for i in range(len(slots))]
        scale = gcd(*entries)
        mirror = np.zeros((26,26),dtype=np.int64)
        for (i,j),value in zip(slots,entries,strict=True):
            mirror[i,j] = value//scale
        if not np.array_equal(mirror@mirror,np.eye(26,dtype=np.int64)) or not np.all(np.abs(mirror).sum(axis=0)==1):
            raise ArithmeticError("The integral Weyl action is not an involutive signed permutation")
        signs = [(int(np.flatnonzero(mirror[:,j])[0]),int(mirror[:,j].sum())) for j in range(26)]
        zero = [word for word in combinations_with_replacement(range(26),3) if not any(self.weight(word))]
        cubic_eq = defaultdict(dict)
        for j,word in enumerate(zero):
            for root in roots:
                for dest,value in self.act(root,word).items():
                    cubic_eq[root,dest][j] = value
        cube,count = fmpz_mat([[row.get(j,0) for j in range(len(zero))] for row in cubic_eq.values()]).nullspace()
        if count!=1:
            raise ArithmeticError("Expected one invariant cubic")
        cubic = {word:int(cube[j,0]) for j,word in enumerate(zero) if cube[j,0]}
        moved = {}
        for word,v in cubic.items():
            indices, factors = zip(*(signs[i] for i in word))
            moved[tuple(sorted(indices))] = v*prod(factors)
        if moved=={word:-v for word,v in cubic.items()}:
            signs = [(i,-s) for i,s in signs]
        elif moved!=cubic:
            raise ArithmeticError("The Weyl intertwiner does not preserve the invariant cubic line")
        return signs

    def shifted(self, word, eigenvalue):
        result = defaultdict(int)
        result[word] = -eigenvalue
        for (i,j),coefficient in self.colour.inverse.items():
            for intermediate,v in self.act(j,word).items():
                for dest,x in self.act(i,intermediate).items():
                    result[dest] += coefficient*v*x
        return {k:v for k,v in result.items() if v}
