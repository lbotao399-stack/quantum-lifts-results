"""Resolve every level-36 predecessor and middle multiplicity by its first-jet flavour."""
from fractions import Fraction
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_scalar_product_fate_20261205"))
from characters import centralizer, character, partitions, singlet_trace, symmetric_product


def calculate():
    target = (4, 4, 4, 2)
    sectors = (
        ("third jet", 11, (1, 1, 1), 0),
        ("second jet", 12, (1, 1), 0),
        ("two second jets, symmetric colour", 10, (2, 1, 1), 1),
        ("two second jets, alternating colour, (2,2)", 10, (2, 2), -1),
        ("two second jets, alternating colour, determinant", 10, (1, 1, 1, 1), -1),
    )
    results = {}
    for name, degree, mark, exchange in sectors:
        rows = []
        for partition in partitions(degree):
            shape = partition[::-1]
            if len(shape) > 4 or any(a > b for a, b in zip(shape, target)):
                continue
            coupling = symmetric_product(shape, mark, target)
            if not coupling:
                continue
            dim = Fraction()
            for cycles in partitions(degree):
                if exchange == 0:
                    colour = singlet_trace(tuple(sorted(cycles + (1,))))
                else:
                    direct = singlet_trace(tuple(sorted(cycles + (1, 1))))
                    transposed = singlet_trace(tuple(sorted(cycles + (2,))))
                    colour = Fraction(direct + exchange * transposed, 2)
                dim += Fraction(character(shape, cycles) * colour, centralizer(cycles))
            if coupling != 1 or dim.denominator != 1:
                raise ArithmeticError("Unexpected flavour multiplicity or nonintegral colour character")
            rows.append({"first_jet_weight": list(shape), "multiplicity": int(dim)})
        results[name] = rows
    counts = [sum(r["multiplicity"] for r in rows) for rows in results.values()]
    if counts != [904, 3720, 4430, 4024, 649] or counts[0] + sum(counts[2:]) != 10007:
        raise ArithmeticError("Character decomposition disagrees with the full jet inventory")
    return results


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2))
