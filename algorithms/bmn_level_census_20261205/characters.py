"""Exact unsigned BMN cochain counts from the adjoint roots and the seven letters."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations
import json
from math import factorial, prod
from pathlib import Path

import numpy as np


def positive_roots(group):
    if group == "G2":
        return [(1, 0), (0, 1), (1, 1), (2, 1), (1, -1), (1, 2)]
    if group != "Sp3":
        raise ValueError("This census covers Sp3 and G2")
    roots = [tuple(2 * int(k == i) for k in range(3)) for i in range(3)]
    for i, j in combinations(range(3), 2):
        for sign in (-1, 1):
            roots.append(tuple(int(k == i) + sign * int(k == j) for k in range(3)))
    return roots


def generate(group, level):
    if level < 0 or level % 2:
        raise ValueError("The native level is twice an integral flavour degree")
    degree = level // 2
    positive = positive_roots(group)
    rank = len(positive[0])
    zero = (0,) * rank
    roots = positive + [tuple(-k for k in root) for root in positive]
    denominator = {zero: 1}
    for root in positive:
        new = Counter(denominator)
        for weight, value in denominator.items():
            new[tuple(x+y for x, y in zip(weight, root))] -= value
        denominator = {w: n for w, n in new.items() if n}
    # Each cycle chooses one letter. The fourth coordinate counts fermions.
    letters = ((1,0,0,0), (0,1,0,0), (0,0,1,0), (0,1,1,1),
               (1,0,1,1), (1,1,0,1), (1,1,1,0))
    totals = defaultdict(Counter)
    moments = {}

    def visit(cycles, size, colours, flavours):
        offset = 2 * size
        moment = sum(sign * int(colours[tuple(k+offset for k in w)])
                     for w, sign in denominator.items() if all(abs(k) <= offset for k in w))
        centralizer = prod(k**n * factorial(n) for k, n in Counter(cycles).items())
        coefficient = factorial(size) // centralizer * moment
        moments[cycles] = moment
        if coefficient:
            for key, n in flavours.items():
                if sum(key[:3]) == degree:
                    totals[size][key] += coefficient * n
        for k in range(cycles[-1] if cycles else 1, degree-size+1):
            # The previous maximum bounds every shifted sum before addition.
            if int(colours.max()) * (len(roots)+rank) > np.iinfo(np.int64).max:
                raise OverflowError("The next torus character needs integer arithmetic of greater width")
            side = colours.shape[0]
            expanded = np.zeros((side+4*k,) * rank, dtype=np.int64)
            center = (slice(2*k, 2*k+side),) * rank
            expanded[center] = rank * colours
            for root in roots:
                start = tuple((2+x)*k for x in root)
                expanded[tuple(slice(i, i+side) for i in start)] += colours
            new = Counter()
            for key, n in flavours.items():
                for a, b, c, f in letters:
                    term = (key[0]+k*a, key[1]+k*b, key[2]+k*c, key[3]+k*f)
                    if sum(term[:3]) <= degree:
                        new[term] += (-n if f and k % 2 == 0 else n)
            visit(cycles+(k,), size+k, expanded, {w: n for w, n in new.items() if n})

    visit((), 0, np.ones((1,)*rank, dtype=np.int64), {(0,0,0,0): 1})
    alternant = []
    for rho in permutations((2,1,0)):
        sign = (-1)**sum(a < b for a, b in combinations(rho, 2))
        alternant.append((tuple(a-b for a, b in zip((2,1,0), rho)), sign))
    columns = []
    for i in range(degree, -1, -1):
        for j in range(min(i, degree-i), -1, -1):
            k = degree-i-j
            if k > j:
                continue
            weight = (i,j,k)
            blocks = []
            for spin in range(2*degree//3 + 1):
                length = degree-spin
                by_fermions = {}
                for fermions in range(spin % 2, min(spin,length)+1, 2):
                    raw = sum(sign*totals[length][(i+a,j+b,k+c,fermions)]
                              for (a,b,c), sign in alternant)
                    multiplicity, remainder = divmod(raw, factorial(length))
                    if remainder or multiplicity < 0:
                        raise ArithmeticError((group, weight, spin, fermions, raw))
                    if multiplicity:
                        by_fermions[str(fermions)] = multiplicity
                blocks.append(dict(spin=spin,length=length,by_fermions=by_fermions,
                                   dimension=sum(by_fermions.values())))
            columns.append(dict(weight=weight,blocks=blocks))
    return dict(group=group, level=level, columns=columns,
                colour_cycle_traces=[dict(cycles=cycles,trace=v) for cycles,v in sorted(moments.items())])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=("G2","Sp3"), required=True)
    parser.add_argument("--level", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = generate(args.group,args.level)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(args.group, len(result["columns"]),
          sum(b["dimension"] > 0 for c in result["columns"] for b in c["blocks"]))
