"""Evaluate a rational two-second-jet cochain and its literal graded classical differential."""
import argparse
from fractions import Fraction
from functools import cache, lru_cache
import gzip
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import random

import numpy as np

from flavour import highest_two
from native_action import alternating, axis_product, bracket, colour_matrices, components, inner, times
from literal_graphs import flags_with_holes
from verify_native import sign

PAIRS = tuple(combinations(range(4), 2))


def trace_word(recipe, columns, fields, first, second, parity):
    @cache
    def word(labels):
        if not labels:
            return np.eye(26, dtype=np.int64)
        if len(labels) == 1:
            return fields[labels[0]]
        return times(word(labels[:-1]), fields[labels[-1]])

    @cache
    def scalar(labels):
        return sum(int(x) for x in word(labels).diagonal())

    @cache
    def opened(u, v):
        a, b = word(u), word(v)
        if recipe["same_trace"]:
            # Tr(first A second B) and Tr(second A first B), in their original order.
            return inner(times(first,a).T,times(second,b)) + parity*inner(times(second,a).T,times(first,b))
        return (inner(first.T,a)*inner(second.T,b) + parity*inner(second.T,a)*inner(first.T,b))
    total = 0
    for permuted in product(*(permutations(col) for col in columns)):
        labels = sum(permuted, ())
        a,b = (tuple(labels[i] for i in slots) for slots in recipe["arms"])
        factor = prod(scalar(tuple(labels[i] for i in slots)) for slots in recipe["spectators"])
        total += prod(sign(p) for p in permuted) * factor * opened(a,b)
    return Fraction(total)


def graph_word(rec, columns, fields, first, second, parity, base):
    lower, upper, denominator = base[rec["width"]]
    slots = tuple(rec.get("slots", ()))
    mode = rec.get("product", "")
    @lru_cache(maxsize=5)
    def half(side, key):
        tensor, mats = (lower, fields.transpose(0,2,1)) if side=="left" else (upper, fields)
        for (_,axes), labels in zip(rec[side], key):
            tensor = alternating(tensor, axes, labels, mats)
        return tensor

    def evaluate(l, r, selected, u, v):
        if mode == "test":
            return inner(u.T,selected[0]) * inner(l,axis_product(r,v,rec["arm"]))
        if mode == "separated":
            return inner(l,r) * inner(u.T,selected[0]) * inner(v.T,selected[1])
        if mode in ("pair","pair1","pair2"):
            a = selected[0] if selected else np.eye(26,dtype=np.int64)
            b = selected[1] if len(selected)==2 else np.eye(26,dtype=np.int64)
            return inner(l,r) * inner(times(u,a).T,times(v,b))
        a,b = rec["marked_arms"]
        r = axis_product(r,v,b)
        if mode=="bridge":
            r = axis_product(r,selected[0],rec["bridge_arm"])
        factor = inner(selected[0].T,selected[1]) if mode=="gram" else 1
        return factor * inner(l,axis_product(r,u,a))

    value = 0
    for fixed, rest, phase in flags_with_holes(tuple(map(len, columns)), slots):
        labels = [tuple(col[i] for i in subset) for col,subset in zip(columns,rest)]
        l,r = (half(side,tuple(labels[col] for col,axes in rec[side])) for side in ("left","right"))
        l = l.transpose(rec["join"])
        selected = [fields[columns[col][j]] for col,j in zip(slots,fixed)]
        value += phase*(evaluate(l,r,selected,first,second) + parity*evaluate(l,r,selected,second,first))
    half.cache_clear()
    return Fraction(value,denominator)


@cache
def rule(shape, parity):
    return highest_two(tuple(map(int, shape)),parity)


def paired(recipe, coupling, fields, u, v, parity, base):
    total = Fraction(0)
    for coeff, (p, q), columns in coupling["terms"]:
        a, b = u[PAIRS.index(tuple(p))], v[PAIRS.index(tuple(q))]
        if np.any(a) and np.any(b):
            term = (trace_word(recipe,columns,fields,a,b,parity) if "arms" in recipe
                    else graph_word(recipe,columns,fields,a,b,parity,base))
            total += coeff * term
    # The coefficient of the two ordered odd parameters contains both placements.
    # Exchanging the complete marked slots reverses the sign in the flavour-colour tensor.
    return 2*total


def evaluate(packet, row, coordinates):
    native, base = components()
    inputs = [coordinates[key] for key in ("first","left_second","right_second")]
    if list(map(len, inputs)) != [4,6,6]:
        raise ValueError("Expected four first jets and six pairs in each exterior test direction")
    (x,sx),(u,su),(v,sv) = [colour_matrices(block,native) for block in inputs]
    changed = [bracket(x[i],x[j]) for i,j in PAIRS]
    parity, recipe = packet["exchange"], packet["recipes"][row]
    coupling = rule(packet["shape"],parity)
    source = paired(recipe,coupling,x,u,v,parity,base)
    image = paired(recipe,coupling,x,changed,v,parity,base)
    degree = sum(map(int,packet["shape"]))
    return source / (sx**degree*su*sv), image / (sx**(degree+2)*sv)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet", type=Path, required=True)
    ap.add_argument("--row", type=int, required=True)
    choice = ap.add_mutually_exclusive_group(required=True)
    choice.add_argument("--coordinates", type=Path)
    choice.add_argument("--seed", type=int)
    args = ap.parse_args()
    data = json.loads(gzip.decompress(args.packet.read_bytes()))
    if args.coordinates:
        coords = json.loads(args.coordinates.read_bytes())
    else:
        rng = random.Random(args.seed)
        coords = {key:[[rng.randrange(-1,2) for _ in range(52)] for _ in range(n)]
                  for key,n in (("first",4),("left_second",6),("right_second",6))}
    src, img = evaluate(data,args.row,coords)
    print(json.dumps({"source":str(src),"Q0":str(img)}))
