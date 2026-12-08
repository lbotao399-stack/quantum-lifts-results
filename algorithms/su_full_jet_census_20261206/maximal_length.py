"""Count the maximal-length relative cohomology and check its native products and boundaries."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path
from zipfile import ZipFile

from bmn_taylor_descendants import finite_cochains, flavour_character, highest_columns, highest_counts, projected_multiplicity
from frontier import CUTOFFS, blocks
from low_levels import native
from review_orbit_level import THEOREM_SHA256
from schur_characters import partitions


ZERO = (0, 0, 0, 0, 0)


def level(w):
    return 2 * sum(w) + sum(w[:2])


def lower(w, index):
    return w[:index] + (w[index]-1,) + w[index+1:]


def colour_orbits(weights, n, cutoff):
    # One basis vector per signed orbit. A repeated odd site monomial has zero symmetrization.
    counts = [[Counter() for _ in range(cutoff+1)] for _ in range(n+1)]
    counts[0][0][ZERO] = 1
    for w in weights:
        degree = level(w)
        if not degree or max(w[:2]) > 1:
            continue
        used = range(n-1, -1, -1) if sum(w[:2]) % 2 else range(n)
        for k in used:
            for j in range(cutoff-degree+1):
                dest = counts[k+1][j+degree]
                for v, count in counts[k][j].items():
                    dest[tuple(x+y for x, y in zip(w, v))] += count
    full = Counter()
    for row in counts:
        for by_level in row:
            full.update(by_level)
    # Remove the invariant centre in the three symmetric and two exterior directions.
    for i in range(2, 5):
        full = {w: full.get(w, 0) - full.get(lower(w, i), 0) for w in weights}
    for i in range(2):
        tracefree = {}
        for w in weights:
            tracefree[w] = full[w] - tracefree.get(lower(w, i), 0)
        full = tracefree
    return full


def cycle_traces(cycles, maximum):
    symmetric = [1] + [0] * maximum
    exterior = [1] + [0] * maximum
    for length in cycles:
        for j in range(length, maximum+1):
            symmetric[j] += symmetric[j-length]
        for j in range(maximum, length-1, -1):
            exterior[j] -= (-1)**length * exterior[j-length]
    for j in range(maximum, 0, -1):
        symmetric[j] -= symmetric[j-1]
    for j in range(1, maximum+1):
        exterior[j] -= exterior[j-1]
    return symmetric, exterior


def weyl_average(weights, n):
    numerators = dict.fromkeys(weights, 0)
    order = factorial(n)
    for cycles in partitions(n):
        centralizer = prod(k**m * factorial(m) for k, m in Counter(cycles).items())
        symmetric, exterior = cycle_traces(cycles, max(map(max, weights)))
        for w in weights:
            trace = exterior[w[0]] * exterior[w[1]] * prod(symmetric[j] for j in w[2:])
            numerators[w] += order // centralizer * trace
    if any(v < 0 or v % order for v in numerators.values()):
        raise ArithmeticError("Invalid invariant multiplicity")
    return {w: v // order for w, v in numerators.items()}


def degree_two_relations(repository):
    native(repository)
    from fortuity.full.letters import Q_letter, is_ferm

    letters = [(1, 0, ()), (0, 1, ()), *((0, 0, (i,)) for i in range(3))]
    if any(Q_letter(x) or is_ferm(x) != (i < 2) for i, x in enumerate(letters)):
        raise ArithmeticError("Incorrect first Taylor letters")
    checked = 0
    for x, y in combinations_with_replacement(letters, 2):
        if set(x[2]).intersection(y[2]):
            continue
        jet = x[0]+y[0], x[1]+y[1], tuple(sorted(x[2]+y[2]))
        terms = Counter()
        for c, a, b in Q_letter(jet):
            terms[a, b] += c
        if x == y:
            if terms != {(x, x): 1}:
                raise ArithmeticError("A repeated dotted derivative has an incorrect square")
        else:
            coefficient = terms[x, y]
            reverse = -coefficient * (-1)**(is_ferm(x) * is_ferm(y))
            if abs(coefficient) != 1 or terms != {(x, y): coefficient, (y, x): reverse}:
                raise ArithmeticError("A degree-two differential is missing a commutator term")
        checked += 1
    return checked


def indecomposable(n, w):
    return int(2 <= sum(w) <= n and max(w[:2]) <= 1)


def check_previous(data, n, counts):
    checked = set()
    for label in ("through16", "level17", "level18", "level19-span", "level20-span"):
        with ZipFile(data / f"su{n}-{label}.zip") as z:
            if label in ("through16", "level17"):
                representatives = [(m, None) for m in z.namelist() if m.startswith(f"su{n}/")]
            else:
                representatives = [(r["member"], r["orbit"]) for r in
                                   json.loads(z.read("level.json"))["representatives"]]
            for member, orbit in representatives:
                record = json.loads(z.read(member))
                w = tuple(record["weight"])
                q = sum(w)
                if "rows" in record:
                    rows = [s for r in record["rows"] if r["length"] == q for s in r["sectors"]]
                    dimensions = [(s["parity"], s["cohomology"], len(s["products_basis"]),
                                   len(s["translations_basis"])) for s in rows]
                    if any(s["fortuitous_quotient"] or s["outgoing_rank"] for s in rows):
                        raise ArithmeticError("Unexpected unstable class or outgoing classical image")
                else:
                    rows = [s for s in record["nonzero_sectors"] if s["length"] == q]
                    dimensions = [(s["parity"], s.get("cohomology", s.get("dimension")),
                                   s["products"], s["translations"]) for s in rows]
                nonzero = [r for r in dimensions if any(r[1:])]
                for v in map(tuple, orbit or [w]):
                    h = counts[v]
                    products = h - int(not q) - indecomposable(n, v)
                    expected = [((-1)**q, h, products, 0)] if h else []
                    if q != sum(v) or v in checked or expected != nonzero:
                        raise ArithmeticError((n, v, member, expected, nonzero))
                    checked.add(v)
    if checked != {w for w in counts if level(w) <= 20}:
        raise ArithmeticError("An earlier ordinary-charge certificate is absent")
    return len(checked)


def previous_overlap(data, n, source, counts):
    # For a maximal-length target the order-r source always has one fewer
    # letter than its own Taylor degree. Only spin zero and spin one enter.
    columns = defaultdict(list)
    for shape, records in highest_columns(source, n).items():
        columns[sum(shape)].append((shape, records))
    native_counts = finite_cochains(data / f"su{n}-cochains.csv.gz", n)
    closed, other_sources = {}, {}
    for w, rows in native_counts.items():
        q = sum(w)
        visible, sources = 0, 0
        for shape, records in columns[q]:
            multiplicity = projected_multiplicity(shape, w)
            visible += multiplicity * records[0][4]
            if len(records) > 1:
                sources += multiplicity * records[1][0]
        if visible != counts[w] or sources > rows[q-1]:
            raise ArithmeticError("The derivative-free descendants or their possible source space differ")
        closed[w] = {0: visible}
        other_sources[w] = {0: rows[q-1] - sources}
    other = highest_counts(other_sources)
    overlap = Counter()
    for w, row in highest_counts(closed).items():
        incoming = sum(other[w[0]-r, w[1]-r, *(v+r for v in w[2:])][0] for r in range(1, w[1]+1))
        irrep_dimension = (w[0]-w[1]+1) * sum(flavour_character(w[2:]).values())
        overlap[sum(w)] += irrep_dimension * max(0, row[0]-incoming)
    full = Counter()
    for w in native_counts:
        full[sum(w)] += counts[w]
    earlier = json.loads((data / f"su{n}-bmn-taylor.json").read_bytes())
    gains = {q: full[q]-overlap[q] for q in full}
    if any(not 0 <= overlap[q] <= full[q] <= earlier["by_degree"][str(q)]["closed"] for q in full):
        raise ArithmeticError("Invalid overlap with the recorded Taylor bound")
    lower = json.loads((data / f"su{n}-schur8-cartan.json").read_bytes())["permanent"]
    layers = json.loads((data / f"su{n}-schur-survivors.json").read_bytes())["degrees"]
    if [r["degree"] for r in layers] != [9, 10]:
        raise ValueError("Incorrect lower Taylor degrees")
    old = lower + sum(r["totals"]["permanent_lower"] for r in layers) + earlier["totals"]["permanent_lower"]
    return dict(previous_all_degrees=old, maximal_by_degree=dict(sorted(full.items())),
                previous_maximal_by_degree=dict(sorted(overlap.items())), additional=sum(gains.values()),
                combined_permanent_lower=old+sum(gains.values()))


def calculate(repository, data, n, source):
    cutoff = CUTOFFS[n]
    weights = sorted({r[2:7] for r in blocks(n, cutoff)}, key=lambda w: (level(w), w))
    counts = colour_orbits(weights, n, cutoff)
    if counts != weyl_average(weights, n):
        raise ArithmeticError("Signed colour orbits and the Weyl average disagree")
    checked = check_previous(data, n, counts)
    theorem = repository / "algorithms/perturbative_cartan_targets.md"
    if sha256(theorem.read_bytes()).hexdigest() != THEOREM_SHA256:
        raise ValueError("The pagewise restriction theorem differs")
    cochains = data / f"su{n}-cochains.csv.gz"
    seen = set()
    by_level = defaultdict(Counter)
    with gzip.open(cochains, "rt") as stream:
        for row in csv.DictReader(stream):
            w = tuple(int(row[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            q = sum(w)
            if int(row["Y"]) != q:
                continue
            p = int(row["C"])
            h = counts[w] if p == (-1)**q else 0
            finite = int(row["finite"])
            if ((w, p) in seen or p not in (-1, 1) or int(row["j"]) != level(w)
                    or int(row["N"]) != n or not 0 <= h <= finite):
                raise ArithmeticError("Inconsistent finite cochain grading")
            seen.add((w, p))
            primitive = indecomposable(n, w) if p == (-1)**q else 0
            unit = int(not q and p == 1)
            if h < primitive + unit:
                raise ArithmeticError("A generator is absent")
            by_level[level(w)].update(blocks=1, nonzero=int(bool(h)), cochains=finite, incoming=finite-h,
                                      cohomology=h, products=h-primitive-unit, generators=primitive, unit=unit)
    if len(seen) != 2*len(weights):
        raise ValueError("A native parity is absent")
    return dict(colours=n, cutoff=cutoff, degree_two_relations=degree_two_relations(repository),
                native_charges_through20=checked, high_degree_overlap=previous_overlap(data, n, source, counts),
                cartan_theorem_sha256=THEOREM_SHA256, cochains_sha256=sha256(cochains.read_bytes()).hexdigest(),
                totals=dict(sum(by_level.values(), Counter())), by_level=dict(sorted(by_level.items())),
                ordinary=[[w, counts[w]] for w in weights])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path, help="Pinned derivative-free highest-weight table")
    parser.add_argument("--colours", choices=(3, 4), required=True, type=int)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.colours, args.source)
    raw = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The maximal-length census differs")
    print(args.colours, result["native_charges_through20"], result["totals"])
