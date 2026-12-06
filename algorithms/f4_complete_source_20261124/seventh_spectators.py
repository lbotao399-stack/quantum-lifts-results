"""Compute the scalar-bracket image on the five spectators of the F4 seventh-power Ward equation."""
import argparse
from collections import defaultdict
from functools import cache
from itertools import product
import json
import os
from pathlib import Path
import sys


DEGREES = ((2, 2, 1), (3, 2, 0), (3, 1, 1), (4, 1, 0))


def native_paths(repository):
    algebra = repository / "algorithms/dual_singlets_20261118"
    page = algebra / "f4/j36_source/first_page"
    sys.path[:0] = [str(page), str(algebra)]
    return page


def compute(repository, solver, destination):
    page = native_paths(repository)
    from mixed_syzygies import Relations
    from one_fermion import orbits

    class FiveScalars(Relations):
        @staticmethod
        def key(spectators):
            # Five slots fit in radix eight. Multiplication of scalar monomials
            # is addition of exponents, including when all four flavours agree in colour.
            return sum(1 << (3 * (52 * flavour + colour)) for flavour, colour in spectators)

        @cache
        def halves(self, slots):
            by_weight = defaultdict(list)
            for colours in product(range(52), repeat=len(slots)):
                if any(a == b and i > j for a, b, i, j in
                       zip(slots, slots[1:], colours, colours[1:])):
                    continue
                weight = tuple(sum(self.c.weights[i][k] for i in colours) for k in range(4))
                by_weight[weight].append(colours)
            return by_weight

        def assignments(self, slots, weight):
            split = len(slots) // 2
            right = self.halves(slots[split:])
            same = 0 < split < len(slots) and slots[split-1] == slots[split]
            for left_weight, choices in self.halves(slots[:split]).items():
                complement = tuple(w-v for w, v in zip(weight, left_weight))
                for prefix in choices:
                    for suffix in right.get(complement, ()):
                        if not same or prefix[-1] <= suffix[0]:
                            yield prefix + suffix

    os.environ["N4_SPARSE_RANK"] = str(solver.resolve())
    engine = FiveScalars()
    historical = json.loads((page / "mixed_221.json").read_bytes())
    controls = {tuple(row["weight"]): row for row in historical["blocks"]}
    destination.mkdir(parents=True, exist_ok=True)
    for weight, size in sorted(orbits(engine.c, 4)):
        name = "_".join(map(str, weight)) + ".json"
        path = destination / name
        if path.exists():
            continue
        results = []
        for degrees in DEGREES:
            row = engine.block(degrees, weight)
            if row["columns"] != row["classical_rank_lower"] + row["known_cycle_rank_lower"]:
                raise ArithmeticError(("unsaturated rational rank", degrees, weight))
            results.append(row)
        if dict(weight=list(weight), orbit=size, **results[0]) != controls[weight]:
            raise ArithmeticError("Rebuilt native rows differ from the earlier (2,2,1) calculation")
        pending = path.with_suffix(".writing")
        pending.write_text(json.dumps(dict(weight=weight, orbit=size, degrees=DEGREES, ranks=results))+"\n")
        pending.replace(path)
        print(weight, [r["classical_rank_lower"] for r in results], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "solver", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("The native rational kernel checks require assertions")
    compute(args.repository.resolve(), args.solver, args.out)
