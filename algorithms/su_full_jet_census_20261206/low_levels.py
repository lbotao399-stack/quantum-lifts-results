"""Solve complete classical levels and compute every binary product and holomorphic translation."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path
import sys
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from flint import fmpq_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "charge_fibre_discovery_20261205"))
from cochains import pivots
from filtered import columns, join, kernel, packed, sub


def native(repository):
    sys.path.insert(0, str(repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"))
    import su_trace_adapter_v1
    return su_trace_adapter_v1


def identity(n):
    matrix = fmpq_mat(n, n)
    for i in range(n):
        matrix[i, i] = 1
    return matrix


def is_zero(matrix):
    return matrix == fmpq_mat(matrix.nrows(), matrix.ncols())


@lru_cache(1024)
def finite_sector(n, shape, abstract_words, colour_method):
    if colour_method == "polynomial":
        from cochains import trace_coordinates
        letters = [(i+1, 0, () if odd else (0,)) for i, (odd, _) in enumerate(shape)]
        content = tuple(l for l, (_, m) in zip(letters, shape, strict=True) for _ in range(m))
        words = [tuple(tuple(letters[i] for i in trace) for trace in w) for w in abstract_words]
        sector = trace_coordinates(n, content, words)
        return sector["basis"], sector["coordinates"]
    from review import multiplicity
    if colour_method == "coefficients":
        from trace_coefficients import quotient
    else:
        from trace_identities import quotient

    profile = tuple(sorted((m, odd) for odd, m in shape))
    return quotient(n, shape, abstract_words, multiplicity(n, profile))


class Cochains:
    def __init__(self, n, charge, length, dimensions, su, colour_method):
        from fortuity.full.letters import is_ferm
        from fortuity.full.words import multitraces_with_letters
        from g2_full_classical_screen_v1 import contents

        formal = sum(a for a, _ in dimensions)
        finite = sum(b for _, b in dimensions)
        self.words, self.pivots = [], []
        self.project = fmpq_mat(finite, formal)
        content_list = ()
        if formal:
            content_list = sorted(contents(charge, length)) if length else ((),)
        for content in content_list:
            words = sorted(multitraces_with_letters(content, length)) if content else [()]
            start, base = len(self.words), len(self.pivots)
            self.words.extend(words)
            if not words:
                continue
            if formal == finite:
                self.pivots.extend(range(start, start+len(words)))
                for i in range(start, start+len(words)):
                    self.project[i, i] = 1
            else:
                counts = Counter(content)
                labels = {l: i for i, l in enumerate(sorted(counts))}
                shape = tuple((is_ferm(l), counts[l]) for l in labels)
                abstract = tuple(tuple(tuple(labels[l] for l in tr) for tr in w) for w in words)
                selected, coordinates = finite_sector(n, shape, abstract, colour_method)
                self.pivots.extend(start+i for i in selected)
                for i, row in enumerate(coordinates):
                    for j, value in enumerate(row):
                        if value != "0":
                            self.project[base+j, start+i] = value
        self.where = {w: i for i, w in enumerate(self.words)}
        if (len(self.where), len(self.words), len(self.pivots)) != (formal, formal, finite):
            raise ArithmeticError(("Native polynomial and character dimensions differ", n, charge, length))
        self.reverse = [(sign, self.where[image]) for sign, image in map(su.conjugate_word, self.words)]
        self.parities = {}
        for parity, expected in zip((-1, 1), dimensions, strict=True):
            # The first column in each two-word orbit is the original pivot of 1 + parity*C.
            orbits = [(i, j, sign) for i, (sign, j) in enumerate(self.reverse)
                      if i < j or (i == j and sign == parity)]
            split = fmpq_mat(formal, len(orbits))
            for k, (i, j, sign) in enumerate(orbits):
                split[i,k] = 1
                split[j,k] += parity*sign
            if (split.ncols(), (self.project*split).rank()) != expected:
                raise ArithmeticError("Stable or finite native parity differs from the registered character")
            self.parities[parity] = split

    def vector(self, expr):
        out = fmpq_mat(len(self.words), 1)
        for word, coefficient in expr.items():
            out[self.where[word], 0] = coefficient
        return out

    def expressions(self, matrix):
        return [{w: matrix[i,j] for i,w in enumerate(self.words) if matrix[i,j]}
                for j in range(matrix.ncols())]


def differential(su, space, target):
    matrix = fmpq_mat(len(target.words), len(space.words))
    entries = []
    for j, w in enumerate(space.words):
        for word, coefficient in su.differential({w: 1}).items():
            i = target.where[word]
            matrix[i,j] = coefficient
            entries.append((i,j,coefficient))
    for i,j,value in entries:
        left,r = target.reverse[i]
        right,s = space.reverse[j]
        if matrix[r,s] != left*right*value:
            raise ArithmeticError('The differential does not commute with charge conjugation')
    projected = target.project*matrix
    finite = columns(projected, space.pivots)
    if finite*space.project != projected:
        raise ArithmeticError("The differential fails finite-colour descent or native conjugation")
    return matrix, finite


def quotient(space, target, outgoing, previous, incoming, parity):
    formal, finite = outgoing
    split = space.parities[parity]
    projected = space.project*split
    selected = pivots(projected)
    frame = columns(split, selected)
    frame_image = columns(projected, selected)
    outgoing_image = finite*frame_image
    cycles = kernel(outgoing_image)
    closed = frame*cycles
    incoming_images = incoming[1]*previous.project*previous.parities[parity]
    boundaries = columns(incoming_images, pivots(incoming_images))
    count = boundaries.ncols()
    chosen = [i-count for i in pivots(join(boundaries, frame_image*cycles)) if i >= count]
    representatives = columns(closed, chosen)
    if count+len(chosen) != closed.ncols() or not is_zero(finite*space.project*representatives):
        raise ArithmeticError("The finite cycles do not split into boundaries and representatives")
    left = fmpq_mat(len(chosen), len(space.pivots))
    if chosen:
        combined = join(boundaries, space.project*representatives)
        coords = pivots(combined.transpose())
        if len(coords) != combined.ncols():
            raise ArithmeticError('The native cohomology chart is singular')
        selectors = fmpq_mat(len(coords), len(chosen))
        for k in range(len(chosen)):
            selectors[count+k,k] = 1
        coefficients = sub(combined,coords,range(len(coords))).transpose().solve(selectors)
        for i, row in enumerate(coords):
            for k in range(len(chosen)):
                left[k,row] = coefficients[i,k]
        lifted = left*space.project
        for j,b in enumerate(space.pivots):
            sign, image = space.reverse[b]
            for k in range(len(chosen)):
                left[k,j] = (left[k,j]+parity*sign*lifted[k,image])/2
    if not is_zero(left*incoming[1]) or left*space.project*representatives != identity(len(chosen)):
        raise ArithmeticError("A nonexactness covector fails the complete incoming space")
    stable_rank = ((left*projected)*kernel(formal*split)).rank() if chosen else 0
    data = dict(parity=parity, incoming_rank=count, outgoing_rank=outgoing_image.rank(),
                cohomology=len(chosen), fortuitous_quotient=len(chosen)-stable_rank,
                class_representatives=packed(representatives), nonexactness_covectors=packed(left))
    return data, space.expressions(representatives), left


def derivative(su, expression, direction):
    result = Counter()
    for word, c in expression.items():
        for i, trace in enumerate(word):
            for j, (a, b, theta) in enumerate(trace):
                letter = (a+int(direction == 0), b+int(direction == 1), theta)
                term = (*word[:i], (*trace[:j], letter, *trace[j+1:]), *word[i+1:])
                sign, image = su.canonical_multi(term)
                if sign:
                    result[image] += c*sign*(1+(a,b)[direction])
    return {w: c for w, c in result.items() if c}


def multiply(su, first, second):
    result = Counter()
    for a, c in first.items():
        for b, d in second.items():
            sign, word = su.canonical_multi((*a, *b))
            if sign:
                result[word] += c*d*sign
    return {w: c for w, c in result.items() if c}


def dressings(su, weight, length, parity, known, space, outgoing, left):
    def coordinates(expression):
        vector = space.project*space.vector(expression)
        if not is_zero(outgoing*vector):
            raise ArithmeticError("A product or total derivative fails native closure")
        return left*vector
    return dressing_images(su, weight, length, parity, known, left.nrows(), coordinates)


def dressing_images(su, weight, length, parity, known, dimension, coordinates):
    images = {"products": [], "translations": []}
    def add(label, identifiers, expression):
        coords = coordinates(expression)
        if not is_zero(coords):
            images[label].append([identifiers, [str(coords[i,0]) for i in range(coords.nrows())]])
    for lower in product(*(range(d+1) for d in weight)):
        upper = tuple(x-y for x,y in zip(weight, lower, strict=True))
        if not any(lower) or not any(upper) or lower > upper:
            continue
        for (y, p), vectors in known[lower].items():
            k = (length-y, parity*p)
            for i, first in enumerate(vectors):
                for j, second in enumerate(known[upper].get(k, ())):
                    if lower == upper and (y, p, i) > (*k, j):
                        continue
                    add("products", [lower, y, p, i, upper, *k, j], multiply(su, first, second))
    for direction in range(2):
        if weight[direction]:
            parent = list(weight)
            parent[direction] -= 1
            for i, vector in enumerate(known[tuple(parent)].get((length, parity), ())):
                add("translations", [direction, i], derivative(su, vector, direction))
    matrices = []
    for label in ("products", "translations"):
        rows = [r for _, r in images[label]]
        matrix = fmpq_mat(rows) if rows else fmpq_mat(0, dimension)
        images[label+"_basis"] = pivots(matrix.transpose())
        matrices.append(matrix.transpose())
    joint = join(*matrices).rank()
    images["intersection"] = sum(m.rank() for m in matrices)-joint
    images["positive_quotient"] = dimension-joint-int(not any(weight) and not length and parity == 1)
    return images


def solve_column(su, n, w, counts, known, colour_method):
    empty = [(0, 0), (0, 0)]
    last = sum(w)
    spaces = {y: Cochains(n, w, y, counts.get(y, empty), su, colour_method) for y in range(-1, last+2)}
    maps = {y: differential(su, spaces[y], spaces[y+1]) for y in range(-1, last+1)}
    rows, classes = [], {}
    for y in range(last+1):
        space = spaces[y]
        if not is_zero(maps[y][0]*maps[y-1][0]):
            raise ArithmeticError("The complete native differential does not square to zero")
        if not space.words:
            continue
        data = dict(length=y, words=space.words, finite_basis=space.pivots, finite_quotient=packed(space.project),
                    classical_differential=packed(maps[y][0]), sectors=[])
        for p in (-1, 1):
            record, expressions, left = quotient(space, spaces[y+1], maps[y], spaces[y-1], maps[y-1], p)
            record.update(dressings(su, w, y, p, known, space, maps[y][1], left))
            if expressions:
                classes[y,p] = expressions
            data["sectors"].append(record)
        rows.append(data)
    return rows, classes


def solve(repository, directory, n, through, archive, colour_method):
    su = native(repository)
    domain = defaultdict(lambda: defaultdict(dict))
    with gzip.open(directory/f"su{n}-cochains.csv.gz", "rt") as f:
        next(f)
        for line in f:
            g, level, a, b, u, v, w, y, p, stable, finite, _ = map(int, line.split(","))
            if g != n:
                raise ValueError("The character table belongs to a different group")
            if level <= through:
                domain[level, (a,b,u,v,w)][y][p] = (stable, finite)
    known = {}
    totals = defaultdict(Counter)
    for (level, w), dimensions in sorted(domain.items()):
        counts = {y: [d[-1], d[1]] for y, d in dimensions.items()}
        rows, known[w] = solve_column(su, n, w, counts, known, colour_method)
        name = f"su{n}/" + "-".join(map(str,w)) + ".json"
        save(archive, name, dict(level=level, weight=w, rows=rows))
        t = totals[level]
        t["registered_blocks"] += 2*len(dimensions)
        for row in rows:
            for sector in row["sectors"]:
                t["cohomology"] += sector["cohomology"]
                t["nonzero"] += bool(sector["cohomology"])
                t["fortuitous"] += sector["fortuitous_quotient"]
                t["products"] += len(sector["products_basis"])
                t["translations"] += len(sector["translations_basis"])
                t["intersection"] += sector["intersection"]
                t["positive_quotient"] += sector["positive_quotient"]
    return [dict(colours=n, level=level, **record) for level, record in sorted(totals.items())]


def save(archive, name, record):
    info = ZipInfo(name)
    info.external_attr = 0o100644 << 16
    archive.writestr(info, json.dumps(record, separators=(",", ":"))+"\n",
                     compress_type=ZIP_DEFLATED, compresslevel=7)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--through", type=int, required=True)
    p.add_argument("--colour-method", choices=("antisymmetrizer", "polynomial"), default="antisymmetrizer")
    p.add_argument("--colours", type=int, choices=(3, 4), required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if not 0 <= a.through <= {3: 30, 4: 28}[a.colours]:
        p.error("The level must be inside the registered frontier")
    temporary = a.out.with_name(a.out.name+".writing")
    with ZipFile(temporary, "w", allowZip64=True) as z:
        rows = solve(a.repository.resolve(), a.data, a.colours, a.through, z, a.colour_method)
        save(z, "levels.json", rows)
    temporary.replace(a.out)
    print(rows[-1], flush=True)
