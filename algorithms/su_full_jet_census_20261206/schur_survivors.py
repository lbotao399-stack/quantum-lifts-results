"""Resolve the Cartan-injective Taylor summands inside partially known ordinary charges."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpq_mat

from cartan_target_support import calculate as target_support
from frontier import CUTOFFS, blocks
from review_schur_census import coefficients
from schur_census import characters, dominant
from schur_characters import branching


def parity_index(row, degree):
    if set(row) != {(y, p) for y in range(degree + 1) for p in (-1, 1)}:
        raise ValueError("Incomplete finite cochain character")
    return [sum(p * (-1)**y * row[y, p][1] for y in range(degree + 1)) for p in (-1, 1)]


def diagram_indices(diagrams, table, indices):
    selected, rows = [], []
    for w in sorted(w for w in indices if w == dominant(w)):
        trial = rows + [table[w]]
        if fmpq_mat(trial).rank() > len(rows):
            rows = trial
            selected.append(w)
        if len(rows) == len(diagrams):
            break
    if len(rows) != len(diagrams):
        raise ValueError("Registered charges do not determine every diagram index")
    matrix = fmpq_mat(rows)
    values = matrix.solve(fmpq_mat([indices[w] for w in selected])).tolist()
    if any(v.q != 1 for row in values for v in row):
        raise ArithmeticError("Nonintegral parity-refined virtual character")
    pairs = [list(map(int, row)) for row in values]
    # The second computation uses strip tableaux for every physical charge.
    for w, expected in indices.items():
        strips = branching(w)
        if [strips.get(s, 0) for s in diagrams] != table[w]:
            raise ArithmeticError("Strip tableaux disagree with signed permutation cycles")
        if [sum(m * pair[j] for m, pair in zip(table[w], pairs, strict=True))
                for j in range(2)] != expected:
            raise ArithmeticError("A parity index fails away from the inversion basis")
    return selected, int(matrix.det()), pairs


def calculate(repository, data, n):
    support_file = data / f"su{n}-cartan-target-support.json"
    recorded = json.loads(support_file.read_bytes())
    support = target_support(repository, data, n)
    if json.loads(json.dumps(support)) != recorded:
        raise ArithmeticError("The certified Cartan weights or native inputs differ")
    return dict(colours=n, support_sha256=sha256(support_file.read_bytes()).hexdigest(),
                degrees=degree_layers(repository, data, n, support))


def degree_layers(repository, data, n, support):
    detected = {q: {tuple(r["diagram"]): r for r in rows} for q, rows in support["detected"].items()}
    cochains = characters(data / f"su{n}-cochains.csv.gz", max(detected))
    registered = {r[2:7] for r in blocks(n, CUTOFFS[n])}

    def injective(w):
        return sum(w) <= 8 or set(branching(w)).issubset(detected.get(sum(w), {}))

    layers = []
    for q, known in sorted(detected.items()):
        diagrams, table = coefficients(q, repository)
        weights = sorted(w for w in registered if sum(w) == q)
        indices = {w: parity_index(cochains[w], q) for w in weights}
        selected, determinant, pairs = diagram_indices(diagrams, table, indices)
        records, sums = [], Counter()
        for i, (shape, pair) in enumerate(zip(diagrams, pairs, strict=True)):
            witness = known.get(shape)
            if witness is None:
                continue
            w = tuple(witness["weight"])
            if table[w][i] != witness["multiplicity"] or not table[w][i] or min(pair) < 0:
                raise ArithmeticError("Invalid injective diagram witness or negative dimension")
            records.append(dict(diagram=shape, negative_parity=pair[0], positive_parity=pair[1],
                                witness=w, weight_multiplicity=table[w][i]))
        if len(records) != len(known):
            raise ValueError("Unknown diagram in the Cartan certificate")
        by_level = {}
        for w in weights:
            # Every outgoing differential has Taylor degree q-r and the stated native shift.
            protected = all(injective((w[0]+r, w[1]+r, *(v-r for v in w[2:])))
                            for r in range(1, min(w[2:])+1))
            ordinary = [sum(m * pair[j] for m, shape, pair in zip(table[w], diagrams, pairs, strict=True)
                            if shape in known) for j in range(2)]
            if injective(w) and ordinary != indices[w]:
                raise ArithmeticError("The resolved summands miss an injective ordinary charge")
            level = 2*q + sum(w[:2])
            counts = by_level.setdefault(level, Counter())
            counts.update(charges=1, exact_charges=int(injective(w)), negative_parity=ordinary[0],
                          positive_parity=ordinary[1], permanent_lower=sum(ordinary) if protected else 0)
            sums.update(negative_parity=ordinary[0], positive_parity=ordinary[1],
                        permanent_lower=sum(ordinary) if protected else 0,
                        earlier_whole_charge_permanent=sum(ordinary) if protected and injective(w) else 0)
        if sums["earlier_whole_charge_permanent"] != support["by_degree"][q]["permanent"]:
            raise ArithmeticError("Complete-charge subcount differs from the independently assembled ledger")
        layers.append(dict(degree=q, registered_charges=len(weights), diagram_count=len(diagrams),
                           inversion_charges=selected, character_determinant=determinant, detected=records,
                           totals=dict(sums), by_level=dict(sorted(by_level.items()))))
    return layers


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--colours", type=int, choices=(3, 4), required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.colours)
    payload = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify.read_bytes() != payload:
        raise ArithmeticError("The Taylor character or permanence bounds differ")
    for layer in result["degrees"]:
        print(args.colours, layer["degree"], len(layer["detected"]), layer["totals"])
