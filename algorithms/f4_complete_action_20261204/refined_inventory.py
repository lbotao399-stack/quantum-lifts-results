"""Refine the existing F4 character by the actual second/third-jet content.

This does not infer a differential rank or manufacture a native basis.
The two predecessor summands are retained separately.  All character
normalizations are those of the pinned public character implementation.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parent / "f4_complete_source_20261124"
sys.path.insert(0, str(PUBLIC))
from character_inventory import singlet_trace, verify_inputs
from character_backend.b2_schur_complex import centralizer, character, partitions


@cache
def refined_jets(cycles, excess):
    """The published jet cycle index, retaining second/third-jet counts."""
    if not cycles:
        return (((), 0, 0, Fraction(1)),) if excess == 0 else ()
    k, rest = cycles[-1], cycles[:-1]
    answer = Counter()
    for extra in range(min(2, excess // k) + 1):
        for jet_cycles in partitions(extra + 1):
            lifted = tuple(k * j for j in jet_cycles)
            for tail, second, third, coefficient in refined_jets(rest, excess - k * extra):
                key = (tuple(sorted(lifted + tail)), second + k * (extra == 1),
                       third + k * (extra == 2))
                answer[key] += coefficient / centralizer(jet_cycles)
    return tuple((*key, value) for key, value in answer.items())


def inventory(length):
    values = Counter()
    shape = (4, 4, 3, 3)
    for cycles in partitions(length):
        colour = singlet_trace(cycles)
        if not colour:
            continue
        outer = Fraction((-1) ** (length - len(cycles)) * colour, centralizer(cycles))
        for jet_cycles, second, third, coefficient in refined_jets(cycles, 14 - length):
            values[second, third] += outer * coefficient * character(shape, jet_cycles)
    if any(value.denominator != 1 or value < 0 for value in values.values()):
        raise ArithmeticError("nonintegral refined multiplicity")
    return [{"first_jets": length - second - third, "second_jets": second,
             "third_jets": third, "dimension": int(value)}
            for (second, third), value in sorted(values.items()) if value]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "refined-inventory.json")
    args = parser.parse_args()
    started = perf_counter()
    inputs = verify_inputs()
    rows = []
    for length, expected in ((12, 10007), (13, 3720), (14, 704)):
        pieces = inventory(length)
        total = sum(piece["dimension"] for piece in pieces)
        if total != expected:
            raise ArithmeticError((length, total, expected))
        row = {"length": length, "summands": pieces, "total": total}
        rows.append(row)
        print(json.dumps(row), flush=True)
    receipt = {"schema": "f4-refined-source-character-v1", "passed": True,
               "source_taylor_partition": [4, 4, 3, 3],
               "ordinary_polarization_highest_weight": [4, 4, 4, 2],
               "arithmetic": "exact rational symmetric-group and integer F4 Weyl characters",
               "rows": rows, "public_character_inputs": inputs,
               "driver_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
               "elapsed_seconds": perf_counter() - started,
               "scope": "Dimensions only. No native basis, incoming rank, cohomology or C04 completion is claimed."}
    args.out.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
