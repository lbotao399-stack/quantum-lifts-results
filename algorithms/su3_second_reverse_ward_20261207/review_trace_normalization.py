"""Compare the coordinate two-loop symbol with literal native trace reconnections."""
import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path

from second_reverse_ward import Operators, digest, INPUTS


BASIS = [{(i, j): 1} for i in range(3) for j in range(3) if i != j]
BASIS += [{(0, 0): 1, (1, 1): -1}, {(1, 1): 1, (2, 2): -1}]


def add(values, key, coefficient):
    if coefficient:
        values[key] = values.get(key, 0) + coefficient
        if not values[key]:
            del values[key]


@cache
def trace(indices):
    value = {(i, i): 1 for i in range(3)}
    for index in indices:
        after = {}
        for (i, j), left in value.items():
            for (k, l), right in BASIS[index].items():
                if j == k:
                    add(after, (i, l), left * right)
        value = after
    return sum(value.get((i, i), 0) for i in range(3))


def expand(multi, op):
    letters = tuple(letter for word in multi for letter in word)
    out = {}
    for colours in product(range(8), repeat=len(letters)):
        coefficient = 1
        at = 0
        for word in multi:
            coefficient *= trace(colours[at:at + len(word)])
            at += len(word)
        if not coefficient:
            continue
        sign, word = op.old.canonical(tuple(zip(letters, colours)))
        add(out, word, sign * coefficient)
    return out


def calculate(repository):
    op = Operators(repository)
    from q2d_exact import Q2d_multi
    beta0, beta1, beta2 = (0, 0, (1, 2)), (0, 0, (0, 2)), (0, 0, (0, 1))
    scalar, scalar_jet = (0, 0, (1,)), (1, 0, (1,))
    curvature, gaugino = (0, 0, (0, 1, 2)), (1, 0, ())
    controls = [((beta0, beta1, beta2),), ((beta0, beta1, beta2, scalar),),
                ((beta0, beta1), (beta2, scalar)), ((beta0, beta1, beta2, scalar_jet),),
                ((beta0, beta1), (beta2, scalar_jet)), ((curvature, beta0, beta1, gaugino),)]
    results = []
    for multi in controls:
        before = expand(multi, op)
        by_coordinates = {}
        for word, coefficient in before.items():
            for target, value in op.q(word, 2):
                add(by_coordinates, target, coefficient * value)
        native = Q2d_multi(multi, 3)
        by_traces = {}
        for word, coefficient in native.items():
            for target, value in expand(word, op).items():
                add(by_traces, target, coefficient * value)
        if by_coordinates != by_traces:
            raise ArithmeticError("The independent trace and coordinate normalizations disagree")
        results.append(dict(input_multitrace=multi, input_coordinate_terms=len(before), native_trace_terms=len(native),
                            output_coordinate_terms=len(by_traces),
                            output=[[target, str(value)] for target, value in sorted(by_traces.items())]))
    if sum(row["output_coordinate_terms"] for row in results) != 432:
        raise ArithmeticError("The nonzero trace controls changed")
    return dict(colours=3, native_input_sha256=INPUTS, component_source_sha256=digest(
                Path(__file__).with_name("second_reverse_ward.py")), controls=results,
                complete_output_coordinate_comparisons=432)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve())
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The complete independent trace receipt differs")
    print(record["complete_output_coordinate_comparisons"])
