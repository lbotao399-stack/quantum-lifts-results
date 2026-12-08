"""Propagate derivative-free cohomology by the forward Taylor shears and bound all incoming images."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns
from frontier import CUTOFFS, blocks
from schur_characters import branching, transpose


@cache
def remove_strip(highest, size):
    # Transpose the diagram. A dotted horizontal strip now removes at most one
    # box in each of its three rows. Interlacing keeps the diagram dominant.
    smaller = []
    for rows in combinations(range(3), size):
        inner = tuple(value-int(i in rows) for i, value in enumerate(highest))
        if inner[0] >= inner[1] >= inner[2] >= 0:
            smaller.append(inner)
    return smaller


def projected_multiplicity(highest, weight):
    a,b,*theta = weight
    return sum(flavour_character(inner)[tuple(theta)] for mid in remove_strip(highest,b)
               for inner in remove_strip(mid,a))


def finite_cochains(path, n):
    counts = defaultdict(Counter)
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f):
            w = tuple(int(row[c]) for c in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            q = sum(w)
            if q<=10:
                continue
            if int(row["N"])!=n or int(row["j"])!=2*q+sum(w[:2]):
                raise ValueError("Incorrect full-jet charge")
            counts[w][int(row["Y"])] += int(row["finite"])
    expected = {r[2:7] for r in blocks(n,CUTOFFS[n]) if sum(r[2:7])>10}
    if set(counts) != expected or any(set(rows) != set(range(sum(w)+1)) for w,rows in counts.items()):
        raise ValueError("The length and ordinary-charge inventory is incomplete")
    return counts


def weyl_shifts():
    for dotted, theta in product(permutations((1,0)), permutations((2,1,0))):
        row = dotted+theta
        sign = (-1)**sum(i<j for order in (dotted,theta) for i,j in combinations(order,2))
        yield tuple(a-b for a,b in zip((1,0,2,1,0),row)), sign


def highest_counts(ordinary):
    shifts = list(weyl_shifts())
    result = {}
    for w in ordinary:
        if w[:2] != tuple(sorted(w[:2],reverse=True)) or w[2:] != tuple(sorted(w[2:],reverse=True)):
            continue
        totals = Counter()
        for shift, sign in shifts:
            other = tuple(a+b for a,b in zip(w,shift))
            for y,d in ordinary.get(other,{}).items():
                totals[y] += sign*d
        if min(totals.values(),default=0)<0:
            raise ArithmeticError("Negative dotted-spin or flavour multiplicity")
        result[w] = totals
    return result


def restrict_character(highest):
    ordinary = defaultdict(Counter)
    for w, by_length in highest.items():
        for a in range(w[1],w[0]+1):
            for v, mult in flavour_character(w[2:]).items():
                charge = a,w[0]+w[1]-a,*v
                for y,d in by_length.items():
                    if d:
                        ordinary[charge][y] += mult*d
    return ordinary


def calculate(repository, data, n, source):
    proof = repository/"algorithms/su3_j30_classical_ranks/bmn_return/README.md"
    proof_hash = sha256(proof.read_bytes()).hexdigest()
    if proof_hash != "f31771534023573ad78ee9ed72f54ec6e2db949f3938ada3fd13e92f4f34d095":
        raise ValueError("The all-order forward shear identity differs")
    bmn_file = data/f"su{n}-bmn-sources.json"
    bmn = json.loads(bmn_file.read_bytes())
    character_file = data/f"su{n}-cochains.csv.gz"
    if (bmn["upstream_git_blob"] != SOURCE_BLOBS[n] or bmn["colours"] != n
            or bmn["native_character_sha256"] != sha256(character_file.read_bytes()).hexdigest()):
        raise ValueError("The native and derivative-free inputs differ")
    highest = defaultdict(dict)
    for v, rows in highest_columns(source, n).items():
        if sum(v)>10:
            highest[sum(v)][v] = rows
    native = finite_cochains(character_file, n)
    complementary = {}
    closed = {}
    for w, rows in native.items():
        q = sum(w)
        strips = branching(w)
        h, m = Counter(), Counter()
        for v, records in highest[q].items():
            mult = projected_multiplicity(v,w)
            if mult != strips.get(transpose(v),0):
                raise ArithmeticError("Removing the dotted strips disagrees with all five Taylor slots")
            if mult:
                for spin, row in enumerate(records):
                    m[q-spin] += mult*row[0]
                    h[q-spin] += mult*row[4]
        if any(not 0 <= h[y] <= m[y] <= d for y,d in rows.items()):
            raise ArithmeticError("The source diagrams exceed the native finite dimension")
        complementary[w] = {y:d-m[y] for y,d in rows.items()}
        closed[w] = h
    # The physical dotted and flavour rotations commute with the charge at
    # every order. An incoming map can only connect identical irreducibles.
    closed_highest = highest_counts(closed)
    other_highest = highest_counts(complementary)
    permanent_highest = {}
    excluded_highest = {}
    for w, hs in closed_highest.items():
        survived, excluded = Counter(), Counter()
        for y, h in hs.items():
            if not h:
                continue
            incoming = 0
            for order in range(1,w[1]+1):
                parent = (w[0]-order, w[1]-order, *(a+order for a in w[2:]))
                incoming += other_highest[parent][y+order-1]
            survived[y] = max(0,h-incoming)
            if not incoming:
                excluded[y] = h
        permanent_highest[w] = survived
        excluded_highest[w] = excluded
    reconstructed = restrict_character(closed_highest)
    ordinary_other = restrict_character(other_highest)
    permanent = restrict_character(permanent_highest)
    no_incoming = restrict_character(excluded_highest)
    by_level = defaultdict(Counter)
    by_degree = defaultdict(Counter)
    ordinary = []
    for w, h in sorted(closed.items()):
        q, dotted = sum(w), sum(w[:2])
        counts = Counter()
        if reconstructed[w] != h or ordinary_other[w] != Counter(complementary[w]):
            raise ArithmeticError("The two rotation characters fail ordinary-weight reconstruction")
        for y, dimension in sorted(h.items()):
            if not dimension:
                continue
            incoming = 0
            for order in range(1,min(w[:2])+1):
                parent = (w[0]-order, w[1]-order, *(a+order for a in w[2:]))
                if 2*sum(parent)+sum(parent[:2]) != 2*q+dotted:
                    raise ArithmeticError("The incoming charge leaves the level")
                incoming += complementary[parent].get(y+order-1,0)
            surviving = max(0, dimension-incoming)
            if not surviving <= permanent[w][y] <= dimension or not dotted and surviving != dimension:
                raise ArithmeticError("An incoming order has a derivative-free target")
            counts.update(closed=dimension, permanent_lower=permanent[w][y],
                          without_incoming=no_incoming[w][y], charge_only_lower=surviving,
                          derivative_free=dimension if not dotted else 0)
        by_level[2*q+dotted].update(counts)
        by_degree[q].update(counts)
        ordinary.append([w,counts["closed"],counts["permanent_lower"]])
    if any(row["derivative_free"] != bmn["by_level"][str(2*q)]["classical"]
           for q,row in by_degree.items()):
        raise ArithmeticError("The pure Taylor weights fail to recover the complete source census")
    totals = sum(by_degree.values(), Counter())
    return dict(colours=n, degrees=sorted(by_degree), bmn_sha256=sha256(bmn_file.read_bytes()).hexdigest(),
                forward_shear_proof_sha256=proof_hash, totals=totals, by_level=dict(sorted(by_level.items())),
                by_degree=dict(sorted(by_degree.items())), ordinary=ordinary)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours",type=int,choices=(3,4),required=True)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=calculate(args.repository.resolve(),args.data,args.colours,args.source)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The Taylor shear census differs")
    print(result["colours"],result["totals"],flush=True)
