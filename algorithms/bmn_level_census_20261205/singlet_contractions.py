"""Construct flavour-singlet trace cochains by integral delta and epsilon contractions."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

from compressed_images import setup


def trace_lengths(total, minimum=2):
    if total == 0:
        yield ()
    for size in range(minimum, total + 1):
        for tail in trace_lengths(total - size, size):
            yield (size, *tail)


@lru_cache(maxsize=16384)
def necklace(trace):
    return min(word[i:] + word[:i] for word in (trace, trace[::-1]) for i in range(len(word)))


def layouts(scalars, fermions, strengths):
    length = scalars + fermions + strengths
    slots = tuple(range(length))
    shapes = list(trace_lengths(length))
    seen = set()
    for odd in combinations(slots, fermions):
        other = [i for i in slots if i not in odd]
        for strength in combinations(other, strengths):
            types = tuple(1 if i in odd else 2 if i in strength else 0 for i in slots)
            for shape in shapes:
                start = 0
                traces = []
                for size in shape:
                    traces.append(necklace(types[start:start+size]))
                    start += size
                seen.add(tuple(sorted(traces)))
    return sorted(seen)


def disjoint_triples(slots):
    if not slots:
        yield ()
        return
    for second, third in combinations(slots[1:], 2):
        triple = (slots[0], second, third)
        rest = tuple(i for i in slots if i not in triple)
        for tail in disjoint_triples(rest):
            yield (triple, *tail)


def independent(row, basis, prime):
    row = {w: c % prime for w, c in row.items() if c % prime}
    while row:
        lead = min(row)
        c = row[lead]
        if lead not in basis:
            inv = pow(c, -1, prime)
            basis[lead] = {w: x*inv % prime for w, x in row.items()}
            return True
        for w, x in basis[lead].items():
            value = (row.get(w, 0) - c*x) % prime
            if value:
                row[w] = value
            else:
                row.pop(w, None)
    return False


@lru_cache(maxsize=None)
def flavour_tensors(scalars, fermions, prime):
    upper = tuple(range(scalars))
    lower = tuple(range(scalars, scalars + fermions))
    small, large = (upper, lower) if scalars <= fermions else (lower, upper)
    if (len(large)-len(small)) % 3:
        return ()
    signs = [(order, (-1)**sum(i > j for i, j in combinations(order, 2)))
             for order in permutations((0, 1, 2))]
    result, basis = [], {}
    for matching in permutations(large, len(small)):
        pairs = tuple(zip(small, matching))
        for triples in disjoint_triples(tuple(i for i in large if i not in matching)):
            tensor = {}
            for colours in product(range(3), repeat=len(pairs)):
                word = [0]*(scalars+fermions)
                for (i, j), value in zip(pairs, colours):
                    word[i] = word[j] = value
                for eps in product(signs, repeat=len(triples)):
                    coefficient = 1
                    for slots, (order, sign) in zip(triples, eps):
                        coefficient *= sign
                        for i, value in zip(slots, order):
                            word[i] = value
                    tensor[tuple(word)] = coefficient
            if independent(tensor, basis, prime):
                result.append(tensor)
    return tuple(result)


def trace_expression(layout, tensors):
    from invariants import canon
    flat = tuple(t for trace in layout for t in trace)
    scalars, fermions = flat.count(0), flat.count(1)
    positions = [i for t in (0, 1) for i, v in enumerate(flat) if v == t]
    lookup = {}
    for indices in {key for tensor in tensors for key in tensor}:
        letters = [6]*len(flat)
        for i, (index, place) in enumerate(zip(indices, positions)):
            letters[place] = index if i < scalars else index+3
        offset = 0
        traces = []
        for raw in layout:
            end = offset+len(raw)
            traces.append(tuple(letters[offset:end]))
            offset = end
        sign, word = canon((), tuple(traces))
        if sign:
            lookup[indices] = (sign, word[1])
    expressions = []
    for tensor in tensors:
        value = Counter()
        for indices, c in tensor.items():
            if indices in lookup:
                sign, word = lookup[indices]
                value[word] += sign*c
        expressions.append({word: c for word, c in value.items() if c})
    return expressions


def contractions(scalars, fermions, strengths, prime, weight):
    if weight is None:
        return flavour_tensors(scalars, fermions, prime)
    from highest_tensors import highest_tensors
    return highest_tensors(scalars,fermions,tuple(n-strengths for n in weight))


def source_groups(spin, prime, weight=None):
    length = 15-spin
    for degree in range(spin % 2, min(spin, length) + 1, 2):
        strengths = (spin-degree)//2
        scalars = length-strengths-degree
        if scalars < 0:
            continue
        tensors = contractions(scalars,degree,strengths,prime,weight)
        if not tensors:
            continue
        for layout in layouts(scalars, degree, strengths):
            basis = {}
            rows = [(i, expr) for i, expr in enumerate(trace_expression(layout, tensors))
                    if independent(expr, basis, prime)]
            if rows:
                yield degree, layout, rows


def check_invariance(expr, singlet=True):
    from hw_extremal import action
    full = {((), word): c for word, c in expr.items()}
    roots = ((0, 1), (1, 0), (1, 2), (2, 1)) if singlet else ((0, 1), (1, 2))
    if any(action(full, i, j) for i, j in roots):
        raise ArithmeticError("An integral source fails a flavour-root equation")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--spin", type=int, choices=(6, 7, 8, 9), required=True)
    parser.add_argument("--all-roots", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    setup(args.repository.resolve())
    counts, terms, checks = Counter(), Counter(), Counter()
    for degree, layout, rows in source_groups(args.spin, 251):
        for _, expr in rows:
            if args.all_roots or not checks[degree]:
                check_invariance(expr)
                checks[degree] += 1
            counts[degree] += 1
            terms[degree] += len(expr)
    result = dict(spin=args.spin, formal_rank_lower=dict(counts), integral_terms=dict(terms),
                  four_flavour_root_checks=dict(checks))
    args.out.write_text(json.dumps(result, indent=2)+"\n")
    print(result)
