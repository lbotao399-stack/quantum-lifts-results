"""Pieri reduction and complete degree-eleven F4 cochain multiplicities."""
import argparse
from fractions import Fraction
from functools import cache
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parent / "f4_complete_source_20261124"
sys.path.insert(0, str(PUBLIC))
from character_inventory import singlet_trace
from character_backend.b2_schur_complex import (
    centralizer, character, multiplicity, partitions, transpose,
)


@cache
def symmetric_product(first, second, target):
    """Frobenius inner product of an induced symmetric-group character."""
    return sum(
        Fraction(character(first, left) * character(second, right)
                 * character(target, tuple(sorted(left + right))),
                 centralizer(left) * centralizer(right))
        for left in partitions(sum(first)) for right in partitions(sum(second))
    )


def horizontal_strip(base, shape):
    """Pieri interlacing for multiplication by a one-row diagram."""
    return (len(shape) <= len(base) + 1
            and all(shape[i] >= n >= (shape[i+1] if i+1 < len(shape) else 0)
                    for i, n in enumerate(base)) if len(shape) >= len(base) else False)


def ordinary_counts(shape):
    size = sum(shape)
    scalar = sum(Fraction(singlet_trace(c) * character(shape, c), centralizer(c))
                 for c in partitions(size))
    # Nine first jets and a distinguished g-valued second jet in wedge^2.
    marked = sum(Fraction(
        singlet_trace(tuple(sorted(c + (1,)))) *
        (character(shape, tuple(sorted(c + (1, 1)))) -
         character(shape, tuple(sorted(c + (2,))))), 2 * centralizer(c))
        for c in partitions(size-2))
    if any(n.denominator != 1 or n < 0 for n in (scalar, marked)):
        raise ArithmeticError("Invalid cochain multiplicity")
    return int(marked), int(scalar)


def calculate():
    nine, final = (3, 3, 3), (4, 4, 4, 2)
    shapes = []
    for part in partitions(11):
        shape = part[::-1]
        if len(shape) > 4:
            continue
        schur = symmetric_product(nine, (2,), shape)
        if schur != int(horizontal_strip(nine, shape)):
            raise ArithmeticError(("Pieri mismatch", shape))
        if not schur:
            continue
        coupled = symmetric_product(shape, (2, 1), final)
        shapes.append({"ordinary_shape": list(shape), "scalar_Pieri_multiplicity": int(schur),
                       "multiplicity_with_closed_mark": int(coupled)})
        if shape[0] > final[0]:
            continue
        marked, scalar = ordinary_counts(shape)
        taylor = transpose(shape)
        if (marked, scalar) != tuple(multiplicity(taylor, length, singlet_trace)
                                    for length in (10, 11)):
            raise ArithmeticError(("ordinary/Taylor mismatch", shape))
        shapes[-1].update({"taylor_shape": list(taylor), "one_marked": marked,
                           "all_scalar": scalar})
    if sum(row["multiplicity_with_closed_mark"] for row in shapes) != 1:
        raise ArithmeticError("The historical product has a single coupling")
    return {"scalar_and_metric": list(nine), "metric": [2],
            "closed_mark": [2, 1], "final_ordinary_highest_weight": list(final),
            "sectors": shapes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = calculate()
    rendered = json.dumps(result, indent=2) + "\n"
    if args.write:
        args.write.write_text(rendered)
    elif json.loads((HERE / "characters.json").read_text()) != result:
        raise ValueError("Published character counts changed")
    print(rendered, end="")
