"""Recover the Taylor hook summands from the one-direction current algebra."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from bmn_taylor_descendants import finite_cochains, highest_counts, projected_multiplicity
from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns
from cartan_taylor import tested_axes
from frontier import CUTOFFS, blocks
from review_orbit_level import THEOREM_SHA256
from schur_characters import branching


def multiplicity(weight, width):
    degree = sum(weight)
    occupied = sum(value > 0 for value in weight)
    odd_leg = sum(max(value - 1, 0) for value in weight[2:])
    remaining = degree - width - odd_leg
    return comb(occupied - 1, remaining) if 0 <= remaining < occupied else 0


def hook_columns(census, review, n):
    tested_axes(census, review)
    cutoff = CUTOFFS[n]
    faces = {(row["dotted"], row["theta"]): row for row in census["charges"]}
    result = {}
    for q in range(11, cutoff // 2 + 1):
        previous = {}
        for a in range(min(q, cutoff - 2*q) + 1):
            face = faces[a, q-a]
            current = {}
            for sector in face["blocks"]:
                key = sector["length"], sector["parity"]
                basis = sector["finite_basis"]
                h, products = len(basis), sector["proper_products"]
                if products != sum(len(monomial) >= 2 for monomial in basis):
                    raise ArithmeticError("The proper products differ from the current-algebra basis")
                totals = (sector["finite_cochains"], sector["finite_incoming"],
                          sector["finite_outgoing"], h, products)
                old = previous.get(key, (0, 0, 0, 0, 0))
                values = tuple(x-y for x, y in zip(totals, old, strict=True))
                dimension, incoming, outgoing, classes, proper = values
                if (min(values) < 0 or dimension-incoming-outgoing != classes or proper > classes
                        or (classes and key[1] != (-1)**key[0])):
                    raise ArithmeticError("Invalid adjacent hook ranks")
                current[key] = values
            if a < q:
                result[q, a+1] = current
            elif any(any(values) for values in current.values()):
                raise ArithmeticError("The terminal one-direction charge contains a second hook")
            previous = current
    return result


def update_incoming(data, n, source, columns, previous):
    """Remove closed hook sectors before bounding the incoming rank on other Taylor classes."""
    derivative_free = defaultdict(dict)
    for shape, sectors in highest_columns(source, n).items():
        derivative_free[sum(shape)][shape] = sectors
    native = finite_cochains(data/f"su{n}-cochains.csv.gz", n)
    closed, former_sources, remaining_sources = {}, {}, {}
    for w, cochains in native.items():
        q = sum(w)
        visible, represented = Counter(), Counter()
        for shape, sectors in derivative_free[q].items():
            multiplicity_bmn = projected_multiplicity(shape, w)
            if multiplicity_bmn:
                for spin, row in enumerate(sectors):
                    visible[q-spin] += multiplicity_bmn * row[4]
                    represented[q-spin] += multiplicity_bmn * row[0]
        complement = Counter({y: d-represented[y] for y,d in cochains.items()})
        former_sources[w] = complement
        remaining = complement.copy()
        for (degree, width), values in columns.items():
            if degree != q or width < 4:
                continue
            m = multiplicity(w, width)
            if m:
                for (length, parity), sector in values.items():
                    remaining[length] -= m*sector[0]
        if min(remaining.values(), default=0) < 0:
            raise ArithmeticError("The disjoint Taylor diagrams exceed the full source cochains")
        remaining_sources[w], closed[w] = remaining, visible

    old = highest_counts(former_sources)
    new = highest_counts(remaining_sources)
    by_degree = defaultdict(Counter)
    for w, row in highest_counts(closed).items():
        q = sum(w)
        dim = (w[0]-w[1]+1) * sum(flavour_character(w[2:]).values())
        parents = [(r, (w[0]-r, w[1]-r, *(value+r for value in w[2:]))) for r in range(1,w[1]+1)]
        for y, h in row.items():
            prior = max(0, h-sum(old[parent][y+r-1] for r,parent in parents))
            refined = max(0, h-sum(new[parent][y+r-1] for r,parent in parents))
            if refined < prior:
                raise ArithmeticError("Removing closed source diagrams weakened a rank bound")
            by_degree[q].update(previous_bmn_lower=dim*prior, bmn_closed=dim*h)
            if y == q:
                by_degree[q].update(previous_maximal_lower=dim*prior, maximal_classes=dim*h)
            else:
                by_degree[q]["additional_bmn_lower"] += dim*(refined-prior)
    archived = json.loads((data/f"su{n}-bmn-taylor.json").read_bytes())
    for q, row in by_degree.items():
        if ((row["previous_bmn_lower"], row["bmn_closed"]) !=
                (archived["by_degree"][str(q)]["permanent_lower"], archived["by_degree"][str(q)]["closed"])
                or row["previous_maximal_lower"] != previous["previous_maximal_by_degree"][str(q)]
                or row["maximal_classes"] != previous["maximal_by_degree"][str(q)]):
            raise ArithmeticError("The previous lower bound or its maximal-length overlap differs")
    return dict(sorted(by_degree.items()))


def calculate(repository, data, n, source):
    names = ["one-direction-census.json", "one-direction-review.json",
             f"su{n}-schur8-cartan.json", f"su{n}-maximal-length.json",
             f"su{n}-bmn-taylor.json", f"su{n}-cochains.csv.gz"]
    pins = {name: sha256((data/name).read_bytes()).hexdigest() for name in names}
    census, review = (next(r for r in json.loads((data/name).read_bytes()) if r["colours"] == n)
                      for name in names[:2])
    support, maximal = (json.loads((data/name).read_bytes()) for name in names[2:4])
    theorem = repository/"algorithms/perturbative_cartan_targets.md"
    if (sha256(theorem.read_bytes()).hexdigest() != THEOREM_SHA256
            or support["theorem_sha256"] != maximal["cartan_theorem_sha256"]
            or support["theorem_sha256"] != THEOREM_SHA256 or maximal["colours"] != n
            or support["colours"] != n or maximal["cutoff"] != CUTOFFS[n]
            or maximal["cochains_sha256"] != pins[names[5]]
            or any(support["input_sha256"][name] != pins[name] for name in names[:2])):
        raise ValueError("The Cartan theorem or checked input differs")
    columns = hook_columns(census, review, n)
    by_degree = defaultdict(Counter)
    by_level = defaultdict(Counter)
    by_shape = []
    for (q, width), values in sorted(columns.items()):
        if width >= 4:
            nonempty = [[y, p, *v] for (y,p), v in values.items() if v[0]]
            by_shape.append(dict(degree=q, first_row=width, sectors=nonempty))

    for _, level, a, b, i, j, k, y, p in blocks(n, CUTOFFS[n]):
        if y or p != 1:
            continue
        w = a, b, i, j, k
        q = sum(w)
        if q <= 10:
            continue
        strips = branching(w)
        counts = Counter()
        for width in range(4, min(q, CUTOFFS[n]-2*q+1)+1):
            copies = multiplicity(w, width)
            if copies != strips.get((width,) + (1,)*(q-width), 0):
                raise ArithmeticError("Strip and exterior-power hook characters differ")
            if not copies:
                continue
            for (length, parity), (_, _, _, h, products) in columns[q, width].items():
                if not h:
                    continue
                if length >= q:
                    raise ArithmeticError("A wider hook overlaps the maximal-length result")
                counts.update(classes=copies*h, proper_products=copies*products)
        by_degree[q].update(counts)
        by_level[level].update(counts)
    totals = sum(by_degree.values(), Counter())
    overlap = maximal["high_degree_overlap"]
    incoming = update_incoming(data, n, source, columns, overlap)
    additional = sum(v["additional_bmn_lower"] for v in incoming.values())
    previous = overlap["combined_permanent_lower"]
    return dict(colours=n, cutoff=CUTOFFS[n], input_sha256=pins, upstream_git_blob=SOURCE_BLOBS[n],
                theorem_sha256=THEOREM_SHA256,
                sector_fields=["length","parity","cochains","incoming","outgoing","cohomology","proper_products"],
                hooks=by_shape, by_degree=dict(sorted(by_degree.items())), by_level=dict(sorted(by_level.items())),
                totals=dict(totals), incoming_bounds=incoming, additional_bmn_lower=additional,
                previous_permanent_lower=previous, combined_permanent_lower=previous+totals["classes"]+additional)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--colours", type=int, choices=(3,4), required=True)
    p.add_argument("--source", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", type=Path)
    mode.add_argument("--out", type=Path)
    args = p.parse_args()
    result = calculate(args.repository, args.data, args.colours, args.source)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif raw != args.verify.read_bytes():
        raise ArithmeticError("The hook certificate differs")
    print(args.colours, result["totals"], result["additional_bmn_lower"], result["combined_permanent_lower"])
