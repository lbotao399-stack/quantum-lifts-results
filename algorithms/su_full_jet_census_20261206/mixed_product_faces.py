"""Certify proper-product ranks by minors of closed traces on mixed Taylor weights."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
import json
from pathlib import Path

from cartan_dressings import Diagonal, PRIME, multiply
from degree_ten_census import digest, read
from low_levels import derivative, native
from odd_translation_rectangle import trace_action
from schur_characters import branching
from sparse_minor import minor


def polarize(su, expression, number, third=0):
    """Coefficient with specified numbers of second- and third-flavour scalar slots."""
    result = Counter()
    for (word,), c in expression.items():
        scalar = [i for i, letter in enumerate(word) if letter[2] == (0,)]
        for sites in combinations(scalar, number):
            for extra in combinations([i for i in scalar if i not in sites], third):
                changed = list(word)
                for flavour, indices in ((1, sites), (2, extra)):
                    for i in indices:
                        a, b, _ = changed[i]
                        changed[i] = a, b, (flavour,)
                result[(tuple(changed),)] += c
    return su.canonical(result)


def factors(su, n, weight, diagonal):
    @cache
    def seed(length, forward, second, third, exterior):
        expr = {(((0, 0, (0,)),) * length,): 1}
        for axis in range(2):
            if forward & (1 << axis):
                expr = trace_action(su, expr, axis, 0, "forward")
        expr = polarize(su, expr, second, third)
        for flavour in range(3):
            if exterior & (1 << flavour):
                expr = trace_action(su, expr, 0, flavour, "translation")
        return expr

    traces = []
    for length in range(2, n + 1):
        for forward, exterior in product(range(4), range(8 if weight[4] else 4)):
            remaining = length - forward.bit_count()
            for second, third in product(range(remaining+1), range(min(weight[4],remaining)+1)):
                if second+third > remaining:
                    continue
                t = (remaining-second-third+(exterior&1), second+((exterior>>1)&1), third+(exterior>>2))
                if any(x > cap for x, cap in zip(t, weight[2:], strict=True)):
                    continue
                expr = seed(length, forward, second, third, exterior)
                for a in range(forward & 1, weight[0] + 1):
                    value = expr
                    for b in range(forward >> 1, weight[1] + 1):
                        if value:
                            w = (a, b, *t)
                            poly = diagonal.expression(value)
                            if poly:
                                traces.append((w, length, value, poly))
                        value = derivative(su, value, 1)
                    expr = derivative(su, expr, 0)

    # At a fixed weight and length one linearly independent set suffices for
    # constructing a lower bound. Keep the original integral traces.
    groups = defaultdict(list)
    for candidate in traces:
        groups[candidate[:2]].append(candidate)
    kept = []
    for key in sorted(groups):
        group = groups[key]
        _, columns, _ = select_minor([v[3] for v in group])
        kept.extend(group[j] for j in columns)
    return kept


def select_minor(vectors):
    monomials = sorted({m for v in vectors for m in v})
    indices = {m: i for i, m in enumerate(monomials)}
    result = minor(len(monomials), ({indices[m]: c % PRIME for m,c in v.items()} for v in vectors))
    return [monomials[i] for i in result["rows"]], result["columns"], result["determinant"]


def weight_minors(su, n, weight):
    chart = Diagonal(n, weight)
    try:
        generators = factors(su, n, weight, chart)
        products = defaultdict(list)

        def extend(rest, start, indices, length, polynomial):
            if not any(rest):
                if len(indices) >= 2:
                    products[length].append((indices, polynomial))
                return
            for j in range(start, len(generators)):
                w, y, _, v = generators[j]
                if any(x > cap for x, cap in zip(w, rest, strict=True)):
                    continue
                remaining = tuple(cap-x for cap,x in zip(rest,w,strict=True))
                odd = (y + sum(w[2:])) % 2
                value = multiply(polynomial, v)
                if value:
                    extend(remaining, j+odd, indices+(j,), length+y, value)

        extend(weight, 0, (), 0, {(0,0):1})
        lengths, used = [], set()
        for length, vectors in sorted(products.items()):
            keys, columns, determinant = select_minor([v for _,v in vectors])
            recipes = [vectors[j][0] for j in columns]
            used.update(i for recipe in recipes for i in recipe)
            lengths.append(dict(length=length, rows=keys, recipes=recipes, determinant=determinant))
        table = []
        lookup = {old:new for new,old in enumerate(sorted(used))}
        for i in sorted(used):
            w, y, expression, _ = generators[i]
            if any(su.differential(expression).values()):
                raise ArithmeticError(("A selected proper factor is not closed", w, y))
            table.append(dict(weight=w, length=y, terms=[[word,c] for word,c in sorted(expression.items())]))
        for row in lengths:
            row["recipes"] = [[lookup[i] for i in factors] for factors in row["recipes"]]
        return dict(weight=weight, factors=table, lengths=lengths,
                    product_lower=sum(len(row["rows"]) for row in lengths))
    finally:
        chart.trace.cache_clear()
        chart.word.cache_clear()


def calculate(repository, data, n):
    su = native(repository)
    if n == 4:
        weights = [(5,4,1,0,0)]
        names = ["su4-degree10-census.json", "su4-product-quotient-window.json"]
    else:
        weights = [(5,5,1,0,0), (7,2,1,1,0)]
        names = ["su3-degree11-extended-census.json", "su3-degree11-all-rotations.json",
                 "su3-rectangle-translation-quotient.json", "su3-product-quotient-window.json"]
    inputs = {name:digest(data/name) for name in names}
    quotient = {tuple(s):k for s,k in read(data/names[-1])["diagram_codimensions"]}
    if n == 4:
        rows = read(data/names[0])["degree_ten"]["detected"]
        dimensions = {tuple(r["diagram"]): r["negative_parity"]+r["positive_parity"] for r in rows}
    else:
        records = read(data/names[0])["detected"] + read(data/names[1])["additional_diagrams"]
        dimensions = {tuple(r["diagram"]):r["negative"]+r["positive"] for r in records}
        exterior = read(data/names[2])
        if (exterior["first_translation_dimension"], exterior["first_dotted_dimension"]) != (320, 128):
            raise ValueError("The exterior descendant of the seven-letter rectangle differs")
    initial = dict(quotient)
    faces = []
    for w in weights:
        face = weight_minors(su,n,w)
        char = branching(w)
        lower = {s:quotient.get(s,int(n==3 and s==(5,5,1))) for s in char}
        h = sum(m*dimensions[s] for s,m in char.items())
        outside = sum(m*lower[s] for s,m in char.items())
        if h != face["product_lower"] + outside:
            raise ArithmeticError(("The two rational bounds do not meet", w, h, face["product_lower"], outside))
        quotient.update(lower)
        faces.append(dict(**face, cohomology=h, quotient=outside))
    degree = sum(weights[0])
    complete = [[s,quotient[s]] for s in sorted(dimensions)]
    if any(sum(s)!=degree for s in dimensions) or len(complete)!={3:56,4:42}[n]:
        raise ValueError("The degree is missing Taylor diagrams")
    return dict(colours=n, degree=degree, prime=PRIME, input_sha256=inputs, faces=faces,
                new_diagrams=[[s,k] for s,k in complete if s not in initial], all_diagrams=complete)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--colours", required=True, type=int, choices=(3,4))
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    destination = parser.add_mutually_exclusive_group(required=True)
    destination.add_argument("--out", type=Path)
    destination.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(),args.data,args.colours)
    raw = (json.dumps(record,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The mixed-face minors differ")
    print(record["new_diagrams"])
