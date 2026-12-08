"""Check Taylor hook ranks using Hilbert factors and subtract rotation characters directly."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

from bmn_sources import flavour_character, highest_columns
from frontier import CUTOFFS
from review_current_algebra import hilbert
from schur_characters import branching, transpose


def review(data, n, source, packet):
    cutoff = CUTOFFS[n]
    if packet["colours"] != n or packet["cutoff"] != cutoff:
        raise ValueError("Incorrect unitary endpoint")
    for name, expected in packet["input_sha256"].items():
        if sha256((data/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Input differs: {name}")
    native = defaultdict(Counter)
    faces = {}
    with gzip.open(data/f"su{n}-cochains.csv.gz", "rt") as stream:
        for row in csv.DictReader(stream):
            w = tuple(int(row[c]) for c in ("n_plus","n_minus","theta_1","theta_2","theta_3"))
            y, p, finite = (int(row[c]) for c in ("Y","C","finite"))
            if sum(w) > 10:
                native[w][y] += finite
            if not (w[1] or w[3] or w[4]):
                faces[w[0],w[2],y,p] = finite
    series = hilbert(n, cutoff)
    single = Counter()
    for d in range(2,n+1):
        for e in (0,1):
            for a in range(e, (cutoff-2*(d-e))//3+1):
                single[a,d-e,d] += 1

    def ranks(q, width):
        result = {}
        incoming = {-1:0, 1:0}
        for y in range(q+1):
            for p in (-1,1):
                h = generators = dimension = 0
                for a in range(width):
                    sign = (-1)**(width-a-1)
                    dimension += sign*faces[a,q-a,y,p]
                    if p == (-1)**y:
                        h += sign*series[a,q-a,y]
                        generators += sign*single[a,q-a,y]
                outgoing = dimension-incoming[p]-h
                if min(outgoing,h,generators,h-generators) < 0:
                    raise ArithmeticError("Negative boundary or cohomology dimension")
                result[y,p] = (dimension,incoming[p],outgoing,h,h-generators)
                incoming[p] = outgoing
        if any(incoming.values()):
            raise ArithmeticError("A boundary leaves the end of the complex")
        return result

    lower = json.loads((data/f"su{n}-schur8.json").read_bytes())
    comparisons = 0
    for layer in lower["degrees"][1:]:
        q = layer["degree"]
        for diagram, row in zip(layer["diagrams"],layer["multiplicities"],strict=True):
            if any(k != 1 for k in diagram[1:]):
                continue
            values = ranks(q, diagram[0])
            for i,(y,p) in enumerate(layer["coordinates"]):
                d,_,_,h,products = values[y,p]
                if row[5*i+1:5*i+5] != [d,h,h,products]:
                    raise ArithmeticError("The independent low-degree Schur calculation disagrees")
                comparisons += 1
    hooks = {}
    for item in packet["hooks"]:
        q, width = item["degree"], item["first_row"]
        shape = (width,) + (1,)*(q-width)
        values = ranks(q,width)
        if (shape in hooks or item["sectors"] != [[y,p,*v] for (y,p),v in values.items() if v[0]]):
            raise ArithmeticError("The Hilbert or cochain character differs")
        hooks[shape] = values
    expected = {(w,)+(1,)*(q-w) for q in range(11,cutoff//2+1) for w in range(4,min(q,cutoff-2*q+1)+1)}
    if set(hooks) != expected:
        raise ArithmeticError("The diagram inventory differs")

    bmn = {transpose(shape): values for shape, values in highest_columns(source,n).items()}
    ordinary = {}
    classes_by_level = defaultdict(Counter)
    for w, dimensions in native.items():
        q = sum(w)
        level = 2*q+sum(w[:2])
        values = Counter()
        for y, d in dimensions.items():
            values["old",y] = values["new",y] = d
        for shape, m in branching(w).items():
            if shape in bmn:
                for spin, r in enumerate(bmn[shape]):
                    y = q-spin
                    values["old",y] -= m*r[0]
                    values["new",y] -= m*r[0]
                    values["closed",y] += m*r[4]
            if shape in hooks:
                for (y,_), (d,_,_,h,products) in hooks[shape].items():
                    values["new",y] -= m*d
                    classes_by_level[level].update(classes=m*h, proper_products=m*products)
        if any(x < 0 for x in values.values()):
            raise ArithmeticError("The subtracted cochains are not disjoint")
        ordinary[w] = values
    for level, row in packet["by_level"].items():
        if classes_by_level[int(level)] != Counter(row):
            raise ArithmeticError("The ordinary hook character gives different totals")

    # Subtract each full irreducible weight diagram, starting with its highest
    # weight. This triangular inversion is independent of Weyl alternation.
    highest = {}
    for w in sorted(ordinary, reverse=True):
        if w[0] < w[1] or not w[2] >= w[3] >= w[4]:
            continue
        contribution = Counter({k:v for k,v in ordinary[w].items() if v})
        if any(v < 0 for v in contribution.values()):
            raise ArithmeticError("A rotation multiplicity is negative")
        highest[w] = contribution
        for a in range(w[1],w[0]+1):
            for t, m in flavour_character(w[2:]).items():
                target = ordinary[a,w[0]+w[1]-a,*t]
                for key, d in contribution.items():
                    target[key] -= m*d
    if any(any(row.values()) for row in ordinary.values()):
        raise ArithmeticError("The ordinary weight diagram failed to reconstruct")
    extra = Counter()
    for w,row in highest.items():
        q = sum(w)
        dimension = (w[0]-w[1]+1)*(w[2]-w[3]+1)*(w[3]-w[4]+1)*(w[2]-w[4]+2)//2
        for y in range(q):
            h = row["closed",y]
            possible = Counter()
            for r in range(1,w[1]+1):
                parent = highest[w[0]-r,w[1]-r,*(k+r for k in w[2:])]
                for key in ("old","new"):
                    possible[key] += parent[key,y+r-1]
            extra[q] += dimension*(min(h,possible["old"])-min(h,possible["new"]))
    if any(v != packet["incoming_bounds"][str(q)]["additional_bmn_lower"] for q,v in extra.items()):
        raise ArithmeticError("The independent incoming bound differs")
    previous = json.loads((data/f"su{n}-maximal-length.json").read_bytes())["high_degree_overlap"]
    totals = sum(classes_by_level.values(), Counter())
    combined = previous["combined_permanent_lower"]+totals["classes"]+sum(extra.values())
    if totals != Counter(packet["totals"]) or combined != packet["combined_permanent_lower"]:
        raise ArithmeticError("The disjoint permanent-class count differs")
    return dict(colours=n, lower_native_comparisons=comparisons, hook_diagrams=len(hooks),
                ordinary_charges=len(native), rotation_highest_weights=len(highest),
                classes=totals["classes"], proper_products=totals["proper_products"],
                additional_bmn_lower=sum(extra.values()), combined_permanent_lower=combined)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--colours", type=int, choices=(3,4), required=True)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("certificate", type=Path)
    a = p.parse_args()
    print(json.dumps(review(a.data, a.colours, a.source, json.loads(a.certificate.read_bytes()))))
