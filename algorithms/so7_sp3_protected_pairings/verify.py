"""Rebuild both full-colour Wick calculations and compare the frozen matrices."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from native import calculate
from predict import predict


def positive_pivots(matrix):
    entries = [[Fraction(x) for x in row] for row in matrix]
    if any(len(row) != len(entries) for row in entries) or entries != list(map(list, zip(*entries))):
        raise ArithmeticError("The radial form is not symmetric")
    pivots = []
    for k, row in enumerate(entries):
        pivot = row[k]
        if pivot <= 0:
            raise ArithmeticError("The radial form has a nonpositive pivot")
        pivots.append(str(pivot))
        for i in range(k + 1, len(entries)):
            factor = entries[i][k] / pivot
            for j in range(k + 1, len(entries)):
                entries[i][j] -= factor * row[j]
    return pivots


def verify():
    root = Path(__file__).resolve().parent
    raw = (root / "prediction.json").read_bytes()
    pin = sha256(raw).hexdigest()
    if pin != "9c02c25e0340f756c2826b8b1c1e12caf715f8c59666d19f710e6cbf92c17d75":
        raise ValueError("The prospectively fixed predictions changed")
    prediction = json.loads(raw)
    if json.loads(json.dumps(predict())) != prediction:
        raise ArithmeticError("The Weyl calculation differs from its registration")
    results = {}
    for group, name in (("SO(7)", "so7.json"), ("USp(6)", "sp3.json")):
        data = (root / name).read_bytes()
        record = json.loads(data)
        if json.loads(json.dumps(calculate(group))) != record:
            raise ArithmeticError(f"The native {group} Wick replay differs")
        count = 0
        dimensions = [1] + [0] * 8
        pivots = []
        for fixed, measured in zip(prediction["blocks"], record["blocks"], strict=True):
            if any(fixed[key] != measured[key]
                   for key in ("degree", "trace_powers", "pairing_over_quadratic_norm_power")):
                raise ArithmeticError(f"A registered {group} pairing failed")
            diagonal = positive_pivots(measured["gram_in_colour_propagator_units"])
            dimensions[measured["degree"]] = len(diagonal)
            count += len(diagonal) * (len(diagonal) + 1) // 2
            pivots.append(diagonal)
        if dimensions != prediction["survivor_dimensions"]:
            raise ArithmeticError("The physical Gram ranks differ from the invariant ring")
        results[group] = {"sha256": sha256(data).hexdigest(), "independent_entries": count,
                          "dimensions": dimensions, "positive_elimination_pivots": pivots}
    return {"prediction_sha256": pin, "groups": results}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
