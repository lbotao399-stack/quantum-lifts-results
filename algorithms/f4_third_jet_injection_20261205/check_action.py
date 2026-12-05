"""Check the coupled rational source and Q0 oracle against native evaluations and adjoint brackets."""
import argparse
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
import random

import numpy as np

from coupling import highest
from native_action import evaluate
from verify import ADJOINT

HERE = Path(__file__).resolve().parent
P = 1009


def checks():
    adj = json.loads(gzip.decompress(ADJOINT.read_bytes()))["scientific"]["matrices"]
    totals = np.zeros((52, 52, 52), dtype=np.int64)
    for j, entries in enumerate(adj):
        for out, i, n, d in entries:
            if d != 1:
                raise ArithmeticError("Nonintegral native adjoint data")
            totals[j, out, i] = n
    result = []
    for code in ("3332", "4331"):
        data = json.loads(gzip.decompress((HERE / "data" / ("third-"+code+".json.gz")).read_bytes()))
        coupling = highest(tuple(map(int, code)), 3)
        rng = random.Random(data["seeds"][0])
        x = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)]
        y = [[rng.randrange(-2, 3) for _ in range(52)] for _ in range(6)]
        test = [rng.randrange(-2, 3) for _ in range(52)]
        pairs, triples = list(combinations(range(4), 2)), list(combinations(range(4), 3))
        z = [[0]*52 for _ in range(4)]
        z[triples.index(tuple(coupling["leading_mark"]))] = test
        brackets = (np.array(x) @ totals.reshape(52, -1)).reshape(4, 52, 52)
        changed = []
        for i, j, k in triples:
            val = (brackets[i] @ y[pairs.index((j,k))] - brackets[j] @ y[pairs.index((i,k))]
                   + brackets[k] @ y[pairs.index((i,j))])
            changed.append(val.tolist())
        selected = {}
        for i, rec in enumerate(data["recipes"]):
            key = rec.get("spectator", str(rec.get("width", "trace")))
            selected.setdefault(key, i)
        for key, i in selected.items():
            src, image = evaluate(data, i, {"first": x, "second": y, "third": z})
            native_residue = src.numerator * pow(src.denominator, -1, P) % P
            expected = coupling["leading_coefficient"] * sum(c*v for c, v in zip(test, data["rows"][i][:52]))
            if native_residue != expected % P:
                raise ArithmeticError(("Coupled rational source has incorrect native value", code, i))
            literal, zero = evaluate(data, i, {"first": x, "second": [[0]*52 for _ in pairs], "third": changed})
            if image != literal or zero:
                raise ArithmeticError(("Adjoint and defining-representation differentials disagree", code, i))
            if key == "trace":
                coeffs = {k: [[str(Fraction(c*2, 3)) for c in row] for row in values]
                          for k, values in (("first", x), ("second", y), ("third", z))}
                if evaluate(data, i, coeffs) != (src * Fraction(2, 3)**12, image * Fraction(2, 3)**13):
                    raise ArithmeticError("Rational jet homogeneity failed")
            result.append({"shape": code, "family": key, "row": i, "source": str(src), "Q0": str(image)})
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = checks()
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads((HERE / "data/third-action-checks.json").read_bytes()):
        raise ArithmeticError("Independent coupled-action controls changed")
    print(json.dumps(result))
