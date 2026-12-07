"""Check every degree-ten multiplicity and both physical levels from the finite cochains."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

from schur_characters import branching, partitions


def check(data, record):
    n = record["colours"]
    layer = record["degree_ten"]
    path = data / f"su{n}-cochains.csv.gz"
    if (n not in (3, 4) or layer["degree"] != 10
            or sha256(path.read_bytes()).hexdigest() != record["input_sha256"][path.name]):
        raise ValueError("Incorrect native character or degree")
    rows = layer["detected"]
    mult = {tuple(row["diagram"]): (row["negative_parity"], row["positive_parity"]) for row in rows}
    if (set(mult) != set(partitions(10)) or len(mult) != len(rows)
            or any(min(pair) < 0 for pair in mult.values())):
        raise ValueError("The Cartan tests must cover every degree-ten diagram")
    for row in rows:
        if branching(tuple(row["witness"])).get(tuple(row["diagram"]), 0) != row["weight_multiplicity"]:
            raise ArithmeticError("The native witness has the wrong diagram multiplicity")

    signs = defaultdict(Counter)
    sectors = set()
    with gzip.open(path, "rt") as stream:
        for item in csv.DictReader(stream):
            w = tuple(int(item[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            j, y, p = (int(item[k]) for k in ("j", "Y", "C"))
            if int(item["N"]) != n or j != 2*sum(w) + sum(w[:2]) or p not in (-1, 1):
                raise ValueError("Invalid physical level, colour or parity")
            if sum(w) != 10 and j not in (21, 22):
                continue
            key = (w, y, p)
            if key in sectors:
                raise ValueError("Duplicate cochain sector")
            sectors.add(key)
            signs[w][p] += p * (-1)**y * int(item["finite"])
    degree = Counter()
    physical = {21: Counter(), 22: Counter()}
    for w, polarities in signs.items():
        if sum(w) == 10:
            branches = branching(w)
            for i, p in enumerate((-1, 1)):
                value = sum(m * mult[s][i] for s, m in branches.items())
                if value != polarities[p]:
                    raise ArithmeticError(("Ordinary Taylor character differs", w, p))
                degree[p] += value
            degree["charges"] += 1
        level = 2*sum(w) + sum(w[:2])
        if level in physical:
            total = physical[level]
            total["charges"] += 1
            total["classes"] += polarities.total()
            total["dotted" if any(w[:2]) else "pure"] += polarities.total()
    totals = layer["totals"]
    if [degree["charges"], degree[-1], degree[1], degree[-1]+degree[1]] != [
            layer["registered_charges"], totals["negative_parity"], totals["positive_parity"],
            totals["permanent_lower"]]:
        raise ArithmeticError("The independent degree-ten totals differ")
    earlier, later = record["level21"], record["level22"]
    if [physical[21]["charges"], physical[21]["classes"], physical[22]["charges"],
        physical[22]["dotted"], physical[22]["pure"], physical[22]["classes"]] != [
            earlier["ordinary_charges"], earlier["permanent"], later["complete_charges"],
            later["dotted_permanent"], later["derivative_free_permanent"], later["permanent"]]:
        raise ArithmeticError("The physical-level totals differ")
    if (earlier["products"] + earlier["translations"] - earlier["intersection"] != earlier["permanent"]
            or earlier["cumulative_permanent"] + later["permanent"] != later["cumulative_permanent"]
            or later["complete_charges"] != later["registered_charges"]):
        raise ArithmeticError("The dressing or cumulative dimensions differ")
    return dict(colours=n, diagrams=len(mult), ordinary_weights=degree["charges"],
                negative=degree[-1], positive=degree[1], level21=physical[21]["classes"],
                level22=physical[22]["classes"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    args = parser.parse_args()
    print(json.dumps(check(args.data, json.loads(args.certificate.read_bytes()))))
