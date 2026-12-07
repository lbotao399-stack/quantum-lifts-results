"""Check the permanent counts using signed cochain sums and a dual character solve."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat
from schur_characters import branching, partitions


def check(data, result, additional=None):
    if result["colours"] != 3 or result["degree"] != 11:
        raise ValueError("Expected the three-colour degree-eleven character")
    if any(sha256((data / f).read_bytes()).hexdigest() != pin for f, pin in result["input_sha256"].items()):
        raise ValueError("The source certificate changed")
    ten = json.loads((data / "su3-degree10-census.json").read_bytes())
    parity = defaultdict(Counter)
    by_level = defaultdict(set)
    with gzip.open(data / "su3-cochains.csv.gz", "rt") as stream:
        for r in csv.DictReader(stream):
            w = tuple(int(r[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            j, y, p = map(int, (r["j"], r["Y"], r["C"]))
            if int(r["N"]) != 3 or j != 2*sum(w) + sum(w[:2]):
                raise ValueError("A physical charge differs")
            by_level[j].add(w)
            parity[w][p] += p * (-1)**y * int(r["finite"])
    degree10 = [w for w in parity if sum(w) == 10]
    if ([sum(parity[w][p] for w in degree10) for p in (-1,1)] !=
            [ten["degree_ten"]["totals"][k] for k in ("negative_parity","positive_parity")]):
        raise ArithmeticError("Degree-ten parity sums differ")
    lower22 = sum(parity[w].total() for w in by_level[22] if sum(w) < 11)
    pure22 = sum(parity[w].total() for w in by_level[22] if sum(w) == 11)
    if [lower22, pure22] != [ten["level22"][k] for k in ("dotted_permanent","derivative_free_permanent")]:
        raise ArithmeticError("Level-22 parity sums differ")

    shapes = partitions(11)
    support = {tuple(r["diagram"]) for r in result["detected"]}
    archives = [data / "su3-degree11-targets.zip"]
    if additional is not None:
        if result["input_sha256"].get(additional.name) != sha256(additional.read_bytes()).hexdigest():
            raise ValueError("The additional native archive is not pinned")
        archives.append(additional)
    witnesses = set()
    for path in archives:
        with ZipFile(path) as z:
            witnesses.update(tuple(json.loads(z.read(f))["weight"]) for f in z.namelist() if f.endswith("/review.json"))
    axis = json.loads((data / "one-direction-census.json").read_bytes())
    for record in next(r for r in axis if r["colours"] == 3)["charges"]:
        a, t = record["dotted"], record["theta"]
        if a+t == 11:
            witnesses.add((a,0,t,0,0))
    if support != set().union(*(branching(w) for w in witnesses)):
        raise ArithmeticError("The tested charges detect different diagrams")

    # Select ordinary charges in reverse order and solve for level functionals.
    # Multiplying those functionals by the measured Euler indices returns the
    # total in the detected diagrams without using their stored multiplicities.
    weights = [w for w in parity if sum(w) == 11]
    rows, values = [], []
    for w in sorted(weights, reverse=True):
        if w[0] < w[1] or not w[2] >= w[3] >= w[4]:
            continue
        row = [branching(w).get(s, 0) for s in shapes]
        if fmpq_mat(rows + [row]).rank() > len(rows):
            rows.append(row)
            values.append([parity[w][-1], parity[w][1]])
        if len(rows) == len(shapes):
            break
    if len(rows) != len(shapes):
        raise ArithmeticError("The registered cochains do not determine the level functionals")
    counts = defaultdict(Counter)
    for w in weights:
        for s, m in branching(w).items():
            if s in support:
                counts[22+sum(w[:2])][s] += m
    totals = [0, 0]
    basis = fmpq_mat(rows).transpose()
    for j, mult in counts.items():
        functional = basis.solve(fmpq_mat([[mult[s]] for s in shapes]))
        evaluated = (functional.transpose() * fmpq_mat(values)).tolist()[0]
        reported = result["by_level"][str(j)]
        if evaluated != [reported["negative"], reported["positive"]]:
            raise ArithmeticError("Independent character sum differs at level " + str(j))
        for k in (0, 1):
            totals[k] += int(evaluated[k])
    old = result["previous_degree_eleven_lower"]
    if (sum(totals) != result["degree_eleven_permanent_lower"] or
            result["full_window_permanent_lower"] != ten["full_window_permanent_lower"] + max(0, sum(totals)-old)):
        raise ArithmeticError("The full-window arithmetic differs")
    return dict(character_rank=len(rows), degree_ten_charges=len(degree10), level22=lower22+pure22,
                degree_eleven_charges=len(weights), negative=totals[0], positive=totals[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--additional", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.data, json.loads(args.certificate.read_bytes()), args.additional), sort_keys=True))
