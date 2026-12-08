"""Read the two adjacent cochains and the outgoing finite-colour identities at every length."""
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


def calculate(folder, colours):
    columns = defaultdict(dict)
    with gzip.open(folder / f"su{colours}-cochains.csv.gz", "rt") as f:
        next(f)
        for line in f:
            n, j, a, b, u, v, w, length, parity, stable, finite, identities = map(int, line.split(","))
            column = columns[j, a, b, u, v, w, parity]
            if n != colours or identities != stable-finite or length in column:
                raise ValueError("Invalid cochain receipt")
            column[length] = (finite, identities)
    totals = Counter()
    by_level = defaultdict(Counter)
    for (level, *weight, _), rows in columns.items():
        if set(rows) != set(range(sum(weight)+1)):
            raise ValueError("A native length is missing")
        for y, (finite, _) in rows.items():
            outgoing, identity = rows.get(y+1, (0,0))
            incoming, _ = rows.get(y-1, (0,0))
            for record in (totals, by_level[level]):
                record["empty"] += int(not finite)
                if finite and not identity:
                    record["nonempty_without_fortuity"] += 1
                if finite and not (incoming or outgoing):
                    record["isolated_nonempty"] += 1
                    record["isolated_cohomology"] += finite
                if finite > incoming + outgoing:
                    record["forced_nonempty_cohomology"] += 1
                    record["sum_of_local_cohomology_lower_bounds"] += finite-incoming-outgoing
    return dict(colours=colours, totals=dict(totals), by_level=[dict(level=j, **r) for j, r in sorted(by_level.items())])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    results = [calculate(a.data, n) for n in (3, 4)]
    if a.out:
        a.out.write_text(json.dumps(results, indent=2)+"\n")
    elif json.loads(a.verify.read_bytes()) != results:
        raise ArithmeticError("The registered cohomology and fortuity bounds differ")
    for row in results:
        print(row["colours"], row["totals"])
