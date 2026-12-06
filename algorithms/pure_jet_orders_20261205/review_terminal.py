"""Recover integral primitives from unit entries and signed edges in the original terminal map."""
import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path


def sparse_columns(record):
    nrows, ncols = record["shape"]
    columns = [{} for _ in range(ncols)]
    for i, j, raw in record["entries"]:
        value = Fraction(raw)
        if not (0 <= i < nrows and 0 <= j < ncols) or i in columns[j] or not value:
            raise ValueError("Invalid sparse entry")
        columns[j][i] = value
    return columns


def apply(columns, coefficients):
    result = defaultdict(Fraction)
    for j, scale in coefficients.items():
        for i, value in columns[j].items():
            result[i] += value * scale
    return {i:v for i,v in result.items() if v}


def review(chart_path, terminal):
    raw = gzip.decompress(chart_path.read_bytes())
    chart = json.loads(raw)
    measured = terminal["terminal"]
    if hashlib.sha256(raw).hexdigest() != measured["chart_sha256"]:
        raise ValueError("Different terminal chart")
    action = sparse_columns(chart["differential"])
    endpoint, = sparse_columns(chart["native_glueball"])
    size, domain = chart["differential"]["shape"]
    if (domain, size) != (len(chart["source_words"]), len(chart["target_words"])):
        raise ValueError("Word inventory does not match the differential")
    # On diagonal odd jets a trace of length greater than two vanishes.
    glu, = [i for i,word in enumerate(chart["target_words"])
            if all(len(tr)==2 and tr[0]!=tr[1] for tr in word)]
    if endpoint != {glu:-1} or any(glu in c for c in action):
        raise ArithmeticError("The native Cartan functional disagrees with the original action")
    edges = defaultdict(list)
    primitive = {}
    used = set()
    for j, col in enumerate(action):
        if len(col)==1:
            (i, value), = col.items()
            if abs(value)==1 and i not in primitive:
                primitive[i] = {j:value}
                used.add(j)
        elif len(col)==2:
            (i,x), (k,y) = col.items()
            if abs(x)!=1 or abs(y)!=1:
                raise ArithmeticError("Expected a signed exchange of adjacent odd letters")
            edges[i].append((k,j,x,y))
            edges[k].append((i,j,y,x))
        elif col:
            raise ArithmeticError("A double jet has at most two splits")
    anchors = len(primitive)
    queue = deque(primitive)
    while queue:
        i = queue.popleft()
        for k,j,x,y in edges[i]:
            if k in primitive:
                continue
            primitive[k] = {l:-x*y*v for l,v in primitive[i].items()}
            primitive[k][j] = y
            queue.append(k)
            used.add(j)
    if set(primitive) != set(range(size))-{glu} or len(used)!=len(primitive):
        raise ArithmeticError("Signed exchanges fail to produce all pure-jet boundaries")
    for i, witness in primitive.items():
        if apply(action,witness)!={i:1}:
            raise ArithmeticError("An integral primitive failed in the original trace basis")
    free = sorted(set(range(domain))-used)
    section = [primitive.get(i,{}) for i in range(size)]
    for j in free:
        witness = {k:-v for k,v in apply(section,action[j]).items()}
        witness[j] = 1
        if apply(action,witness) or set(witness).intersection(free)!={j}:
            raise ArithmeticError("The integral kernel chart is incomplete")
    # Test the published elimination chart separately, including its gauge choice.
    pivots = chart["ordered_pivot_columns"]
    complement = chart["free_columns"]
    if sorted(pivots+complement)!=list(range(domain)):
        raise ValueError("The published free and pivot coordinates do not partition the source")
    square = [action[j] for j in pivots]+[endpoint]
    inverse = sparse_columns(chart["image_and_class_inverse"])
    if len(square)!=size or len(inverse)!=size:
        raise ValueError("The published image/class decomposition has the wrong dimensions")
    for j in range(size):
        if apply(square,inverse[j])!={j:1} or apply(inverse,square[j])!={j:1}:
            raise ArithmeticError("The published inverse failed on an original basis vector")
    kernel = sparse_columns(chart["homogeneous"])
    if len(kernel)!=len(complement):
        raise ArithmeticError("The published homogeneous basis has the wrong dimension")
    for j,vector in zip(complement,kernel,strict=True):
        if apply(action,vector) or {k:v for k,v in vector.items() if k in complement}!={j:1}:
            raise ArithmeticError("The published homogeneous chart failed substitution")
    return {"native_rank":len(primitive),"unit_anchors":anchors,
            "additional_primitives_from_signed_edges":len(primitive)-anchors,
            "integral_primitive_support_sizes":dict(sorted(Counter(map(len,primitive.values())).items())),
            "independent_homogeneous_vectors":len(free),"published_homogeneous_vectors":len(kernel),
            "inverse_products_checked":2,"cartan_coordinate_zero_based":glu,
            "source_columns":domain,"target_rows":size}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("chart","terminal","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    result=review(args.chart,json.loads(args.terminal.read_bytes()))
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result)
