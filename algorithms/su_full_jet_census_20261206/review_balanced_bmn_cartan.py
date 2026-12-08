"""Recover the sixteen degree-eleven multiplicities solely from signed finite cochain characters."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpq_mat
from review_schur_census import coefficients


def review(repository, data, certificate):
    n = certificate["colours"]
    path = data / f"su{n}-cochains.csv.gz"
    if sha256(path.read_bytes()).hexdigest() != certificate["input_sha256"][path.name]:
        raise ValueError("The finite-colour cochain character changed")
    parity = defaultdict(Counter)
    with gzip.open(path, "rt") as stream:
        for r in csv.DictReader(stream):
            w = tuple(int(r[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            if sum(w) != 11:
                continue
            if int(r["N"]) != n or int(r["j"]) != 22 + sum(w[:2]):
                raise ValueError("Wrong colour or physical level")
            p = int(r["C"])
            parity[w][p] += p * (-1)**int(r["Y"]) * int(r["finite"])
    shapes, table = coefficients(11, repository)
    narrow = [i for i, s in enumerate(shapes) if s[0] <= 3]
    pure = sorted(w for w in parity if w[:2] == (0,0) and w[2] >= w[3] >= w[4])
    w = tuple(certificate["charge"])
    if ({i for i,m in enumerate(table[w]) if m} != set(narrow)
            or len(narrow) != len(pure) or len(pure) != certificate["diagrams"]):
        raise ArithmeticError("The balanced weight does not detect the full pure character")
    matrix = fmpq_mat([[table[v][i] for i in narrow] for v in pure])
    determinant = matrix.det()
    if abs(determinant) != 1:
        raise ArithmeticError("The pure character basis is not unimodular")
    values = matrix.solve(fmpq_mat([[parity[v][-1], parity[v][1]] for v in pure])).tolist()
    if any(x.q != 1 or x < 0 for row in values for x in row):
        raise ArithmeticError("Invalid unsigned multiplicity in the Cartan-detected diagrams")
    sums = defaultdict(Counter)
    for v in parity:
        counts = {p: sum(table[v][i] * int(row[k]) for i,row in zip(narrow,values,strict=True))
                  for k,p in enumerate((-1,1))}
        if v[:2] == (0,0) and counts != parity[v]:
            raise ArithmeticError("The reconstruction fails on an ordinary derivative-free weight")
        sums[22 + sum(v[:2])].update(counts)
    by_level = {str(j): counts.total() for j,counts in sums.items()}
    if (by_level != certificate["narrow_by_level"] or len(parity) != certificate["registered_degree_eleven_charges"]
            or sum(by_level.values()) != certificate["narrow_permanent"]
            or parity[w].total() != certificate["classical_at_charge"]):
        raise ArithmeticError("The independent parity reconstruction differs")
    return dict(character_rank=len(pure), determinant=int(determinant), ordinary_charges=len(parity),
                negative=sum(t[-1] for t in sums.values()), positive=sum(t[1] for t in sums.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    print(json.dumps(review(args.repository.resolve(), args.data, json.loads(args.certificate.read_bytes()))))
