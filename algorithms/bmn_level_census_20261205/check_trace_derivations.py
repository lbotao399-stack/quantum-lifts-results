"""Compare free-letter, trace, flavour and selected-column calculations with the native algebra."""
import argparse
from itertools import product
import json
from pathlib import Path
from random import Random
from zipfile import ZipFile

import numpy as np
from flint import nmod_mat

from compressed_images import setup
from paired_sources import expression
from prime251_elimination import factor
from trace_derivations import action, check_square, expand, normal_trace, substitute


def compare_word(word):
    from fortuity.bmn.words import Q_expr, Q_multi
    from hw_extremal import action as direct_root
    from protected import graph_expr

    image = Q_multi(word)
    if Q_expr(image) or {w:c for (_,w),c in graph_expr(image).items()} != dict(action(word, ())):
        raise ArithmeticError("The trace differential or its square differs")
    for ij in ((0,1),(1,0),(1,2),(2,1)):
        native = direct_root({((),word):1}, *ij)
        if {w:c for (_,w),c in native.items()} != dict(action(word, ij)):
            raise ArithmeticError("The flavour root actions differ")


def compare_packet(data, name, spin):
    from fortuity.bmn.words import Q_expr
    from protected import graph_expr

    with ZipFile(data / name) as archive:
        packet = json.loads(archive.read(f"{spin}/boundary.json"))
    weight, rows = tuple(packet["highest_weight"]), packet["witnesses"]
    roots = ((0,1),(1,0),(1,2),(2,1)) if weight == (5,5,5) else ((0,1),(1,2))
    count = min(13,len(rows))
    for i in range(count):
        layout, assignment = rows[(len(rows)-1)*i//max(count-1,1)]
        source = expression(weight, tuple(map(tuple,layout)), assignment)
        if any(expand(source, ij) for ij in roots):
            raise ArithmeticError("The archived source fails a root equation")
        if expand(source) != {w:c for (_,w),c in graph_expr(Q_expr(source)).items()}:
            raise ArithmeticError("The full integral source image differs")
        for word in list(source)[:3]:
            compare_word(word)
    return count


def compare_columns():
    rng = np.random.default_rng(310580)
    cases = 0
    for size in (0,1,7,19,37,73):
        for case in range(7):
            values = rng.integers(0,251,(size,2*size+5),dtype=np.uint16)
            columns = rng.choice(values.shape[1],size,replace=False)
            if case == 0 and size:
                values[:,columns[0]] = 0
            if case == 1 and size >= 7:
                values[:5,columns[:5]] = 0
            rhs = rng.integers(0,251,(size,4),dtype=np.uint16)
            det, solution = factor(values,rhs,block_size=5,tile_height=11,columns=columns)
            square = values[:,columns].astype(np.int64)
            expected = int(nmod_mat(square.tolist(),251).det()) if size else 1
            if det != expected or (det and np.any((square @ solution-rhs) % 251)):
                raise ArithmeticError("The selected-column determinant or solve differs")
            cases += 1
    return cases


def compare(repository, data):
    setup(repository)
    from fortuity.bmn.words import canon_multi
    from invariants import canon, trace_canon

    check_square()
    rotations = 0
    rng = Random(301219)
    words = (t for n in range(2,6) for t in product(range(7),repeat=n))
    longer = (tuple(rng.randrange(7) for _ in range(rng.randrange(6,16))) for _ in range(1800))
    for sequence in (words, longer):
        for t in sequence:
            if normal_trace(t) != trace_canon(t):
                raise ArithmeticError("A cyclic or reverse trace sign differs")
            rotations += 1
    rng = Random(25631)
    multitraces = set()
    while len(multitraces) < 500:
        traces = [tuple(rng.randrange(7) for _ in range(rng.randrange(2,6)))
                  for _ in range(rng.randrange(1,5))]
        sign, key = canon((),traces)
        if sign:
            multitraces.add(key[1])
    for word in sorted(multitraces):
        compare_word(word)
    factors = sorted({t for w in multitraces for t in w})
    for _ in range(8000):
        others = tuple(sorted(rng.sample(factors,rng.randrange(6))))
        i = rng.randrange(len(others)+1)
        t = rng.choice(factors if not others or rng.randrange(2) else others)
        sign, result = substitute(others,i,t)
        original, expected = canon_multi(others[:i]+(t,)+others[i:])
        if sign != original or (sign and result != expected):
            raise ArithmeticError("A graded trace exchange differs")
    count = sum(compare_packet(data,name,spin) for name,spin in (
        ("middle-Sp3-9-3-3.zip",3),("middle-G2-7-4-4.zip",4),
        ("highest-Sp3-5-5-5.zip",5),("middle-Sp3-8-5-2.zip",4)))
    return dict(free_letter_squares=7, trace_orientations=rotations, products=len(multitraces),
                root_comparisons=4*len(multitraces), graded_insertions=8000,
                native_highest_sources=count, selected_column_solves=compare_columns())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    args = p.parse_args()
    print(json.dumps(compare(args.repository.resolve(), args.data), sort_keys=True))
