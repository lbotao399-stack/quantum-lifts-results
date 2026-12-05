"""Evaluate a selected native source and its literal differential in rational colour coordinates."""
import argparse
from fractions import Fraction
from functools import cache
import gzip
from itertools import combinations, permutations, product
import json
from math import lcm, prod
from pathlib import Path
import random
import sys

import numpy as np

from coupling import highest

HERE = Path(__file__).resolve().parent
SCALAR = HERE.parent / "f4_scalar_product_fate_20261205"
sys.path[:0] = [str(SCALAR / "degree13"), str(SCALAR)]
from literal_graphs import flags_with_holes
from verify_action import components
from verify_native import sign


def magnitude(value):
    return max(abs(int(value.min(initial=0))), abs(int(value.max(initial=0))))


def times(left, right):
    if left.shape[-1] * magnitude(left) * magnitude(right) >= 2**61:
        return left.astype(object) @ right.astype(object)
    return left @ right


def axis_product(tensor, matrix, axis):
    moved = np.moveaxis(tensor, axis, 0)
    acted = times(matrix, moved.reshape(26, -1)).reshape(moved.shape)
    return np.moveaxis(acted, 0, axis)


def alternating(tensor, axes, labels, fields):
    current = {(): tensor}
    for depth, axis in enumerate(axes):
        new = {}
        for subset in combinations(labels, depth + 1):
            terms = [axis_product(current[subset[:j] + subset[j+1:]], fields[k], axis)
                     for j, k in enumerate(subset)]
            use_object = sum(magnitude(v) for v in terms) >= 2**61
            v = np.zeros(tensor.shape, dtype=object if use_object else terms[0].dtype)
            for j, entry in enumerate(terms):
                v = v + (-1)**(depth-j) * entry
            new[subset] = v
        current = new
    return current[tuple(labels)]


def inner(left, right):
    a, b = left.ravel(), right.ravel()
    bound = magnitude(a) * magnitude(b)
    if not bound:
        return 0
    if bound >= 2**61:
        return sum(int(x) * int(y) for x, y in zip(a, b))
    block = max(1, (2**61 - 1) // bound)
    return sum(int(a[j:j+block] @ b[j:j+block]) for j in range(0, len(a), block))


@cache
def exchange_numerator():
    _, base = components()
    path = HERE.parent / "f4_native_checkpoint_20261204/albert_bank/input-verification.json"
    inverse = np.zeros((26, 26), dtype=np.int64)
    for i, j, n, d in json.loads(path.read_bytes())["inverse_metric"]:
        v = 3 * Fraction(n, d)
        if v.denominator != 1:
            raise ArithmeticError("Incorrect inverse-metric denominator")
        inverse[i, j] = v.numerator
    lower = base[4][0].transpose(0, 2, 1, 3)
    return axis_product(axis_product(lower, inverse, 0), inverse, 1).reshape(676, 676)


def graph(recipe, columns, fields, test, base):
    lower, upper, denominator = base[recipe["width"]]
    dual = fields.transpose(0, 2, 1)
    slots = tuple(recipe.get("slots", ()))
    heights = tuple(map(len, columns))
    flags = flags_with_holes(heights, slots) if slots else [((), tuple(tuple(range(h)) for h in heights), 1)]
    answer = 0
    for fixed, rest, phase in flags:
        labels = [tuple(col[i] for i in subset) for col, subset in zip(columns, rest)]
        left, right = lower, upper
        for col, axes in recipe["left"]:
            left = alternating(left, axes, labels[col], dual)
        for col, axes in recipe["right"]:
            right = alternating(right, axes, labels[col], fields)
        if "exchange" in recipe:
            pair = recipe["exchange"]
            moved = np.moveaxis(right, pair, (0, 1))
            e = times(exchange_numerator(), moved.reshape(676, 676)).reshape(moved.shape)
            right = np.moveaxis(e, (0, 1), pair)
        fixed = [columns[col][i] for col, i in zip(slots, fixed)]
        mode = recipe.get("spectator")
        if mode == "bridge":
            left = axis_product(left, fields[fixed[0]].T, recipe["bridge_arm"])
        left = left.transpose(recipe["join"])
        if mode in ("test1", "test2", "gram_test"):
            word = fields[fixed[-1] if mode == "gram_test" else fixed[0]]
            gram = inner(fields[fixed[0]].T, fields[fixed[1]]) if mode == "gram_test" else 1
            if mode == "test2":
                word = times(word, fields[fixed[1]])
            answer += phase * gram * inner(test.T, word) * inner(left, right)
        else:
            right = axis_product(right, test, recipe["arm"])
            gram = inner(fields[fixed[0]].T, fields[fixed[1]]) if mode == "gram" else 1
            answer += phase * gram * inner(left, right)
    return Fraction(answer, denominator * (27 if "exchange" in recipe else 1))


def trace(recipe, columns, fields, test):
    tail, spectators = recipe["traces"]
    @cache
    def word(labels):
        if len(labels) == 1:
            return fields[labels[0]]
        return times(word(labels[:-1]), fields[labels[-1]])
    @cache
    def closed(labels):
        return sum(int(v) for v in word(labels).diagonal())
    @cache
    def opened(labels):
        return inner(test.T, word(labels))
    result = 0
    for flags in product(*(permutations(col) for col in columns)):
        phase = prod(sign(f) for f in flags)
        labels = sum(flags, ())
        result += phase * opened(tuple(labels[i] for i in tail)) * prod(
            closed(tuple(labels[i] for i in factor)) for factor in spectators)
    for fun in (opened, closed, word):
        fun.cache_clear()
    return Fraction(result)


def bracket(a, b):
    # Each individual product is bounded below 2^61 or uses Python integers.
    return times(a, b) - times(b, a)


def value(recipe, coupling, fields, marked, base):
    total = Fraction()
    for coeff, mark, columns in coupling["terms"]:
        test = marked[tuple(mark)]
        if not np.any(test):
            continue
        entry = trace(recipe, columns, fields, test) if "traces" in recipe else graph(
            recipe, columns, fields, test, base)
        total += coeff * entry
    return total


def colour_matrices(coords, native):
    """Return integral defining matrices and their common positive denominator."""
    ordered = [[Fraction(str(v)) for v in row] for row in coords]
    if any(len(row) != 52 for row in ordered):
        raise ValueError("Each jet requires all 52 native colour coefficients")
    scale = lcm(*(v.denominator for row in ordered for v in row))
    numbers = [[int(scale*v) for v in row] for row in ordered]
    bound = max(sum(abs(v) for v in row) for row in numbers) * magnitude(native)
    dtype = np.int64 if bound < 2**60 else object
    mats = np.asarray(numbers, dtype=dtype) @ native.reshape(52, 676)
    return mats.reshape(len(coords), 26, 26), scale


def evaluate(packet, index, coordinates):
    native, base = components()
    shape = tuple(map(int, packet["shape"]))
    # The Young shape counts first jets; the distinguished field contributes its Taylor degree.
    order = sum((4, 4, 4, 2)) - sum(shape)
    coupling = highest(shape, order)
    first, second, third = (coordinates[k] for k in ("first", "second", "third"))
    if list(map(len, (first, second, third))) != [4, 6, 4]:
        raise ValueError("Native coordinates require four first, six second and four third jets")
    x, sx = colour_matrices(first, native)
    ys, sy = colour_matrices(second, native)
    zs, sz = colour_matrices(third, native)
    y = dict(zip(combinations(range(4), 2), ys))
    z = dict(zip(combinations(range(4), 3), zs))
    if order == 2:
        test = y
        source_scale, image_scale = sy, sx**2
        changed = {(i, j): bracket(x[i], x[j]) for i, j in y}
    elif order == 3:
        test = z
        source_scale, image_scale = sz, sx*sy
        changed = {}
        for i, j, k in z:
            a, b, c = bracket(x[i], y[j, k]), bracket(x[j], y[i, k]), bracket(x[k], y[i, j])
            if magnitude(a) + magnitude(b) + magnitude(c) >= 2**61:
                a = a.astype(object)
            changed[i, j, k] = a - b + c
    else:
        raise ValueError("Expected one independent second or third jet")
    recipe = packet["recipes"][index]
    x_scale = sx**sum(shape)
    return (value(recipe, coupling, x, test, base) / (x_scale * source_scale),
            value(recipe, coupling, x, changed, base) / (x_scale * image_scale))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--row", type=int, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--coordinates", type=Path)
    source.add_argument("--seed", type=int)
    args = parser.parse_args()
    data = json.loads(gzip.decompress(args.packet.read_bytes()))
    if args.coordinates:
        coords = json.loads(args.coordinates.read_bytes())
    else:
        rng = random.Random(args.seed)
        coords = {k: [[rng.randrange(-2, 3) for _ in range(52)] for _ in range(n)]
                  for k, n in (("first", 4), ("second", 6), ("third", 4))}
    result, action = evaluate(data, args.row, coords)
    print(json.dumps({"source": str(result), "Q0": str(action)}))
