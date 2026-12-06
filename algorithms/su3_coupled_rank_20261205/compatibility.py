"""Export the rational compatibility conditions between individually soluble targets."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mat

from shared_targets import interface_batches, read, write


def construct(folders, joint, destination):
    packet = read(joint / "chart.json.gz")
    report = read(joint / "result.json")
    if sha256((joint / "chart.json.gz").read_bytes()).hexdigest() != report["chart_sha256"]:
        raise ValueError("The joint chart has changed")
    charts = [(folder, read(folder / "result.json")) for folder in folders]
    addresses = []
    for (folder, chart), local in zip(charts, packet["local"], strict=True):
        if sha256((folder / "result.json").read_bytes()).hexdigest() != local["result_sha256"]:
            raise ValueError("The local pivot coordinates have changed")
        for j in local["shared_pivot_positions"]:
            addresses.append((chart["order"], chart["target"], j))
    columns = packet["interface_minor_columns"]
    chosen = set(columns)
    missing = [j for j in range(len(addresses)) if j not in chosen]
    # First read only the globally independent source rows. Their integrality
    # factors cancel between the selected and missing columns of each row.
    selected = set(packet["interface_pivots"])
    full = {}
    for indices, rows, _ in interface_batches(charts, packet["local"], len(addresses)):
        for i, (_, row) in zip(indices, rows, strict=True):
            if i in selected:
                full[i] = row
    if full.keys() != selected:
        raise ArithmeticError("Missing an independent native source variable")
    pivot_rows = [full[i] for i in packet["interface_pivots"]]
    square = fmpz_mat(len(columns), len(columns), [row[j] for row in pivot_rows for j in columns])
    if square != fmpz_mat(len(columns), len(columns), [v for row in packet["pivot_numerators"] for v in row]):
        raise ArithmeticError("The streamed interface differs from its pivot square")
    relations = []
    if missing:
        if columns:
            omitted = fmpz_mat([[row[j] for j in missing] for row in pivot_rows])
            num, den = square.solve(omitted).numer_denom()
            den = int(den)
        else:
            den = 1
        for k, j in enumerate(missing):
            weights = [(col, -int(num[h, k])) for h, col in enumerate(columns) if num[h, k]]
            weights.append((j, den))
            divisor = gcd(*(abs(v) for _, v in weights))
            sign = 1 if den > 0 else -1
            terms = [[*addresses[col], sign * v // divisor] for col, v in sorted(weights)]
            relations.append({"distinguished": list(addresses[j]), "terms": terms})
    # On each distinguished position all other exported covectors vanish.
    result = {"targets": report["targets"], "joint_chart_sha256": report["chart_sha256"],
              "local_result_sha256": [x["result_sha256"] for x in packet["local"]],
              "relations": relations}
    write(destination, result)
    supports = Counter(tuple(sorted({(o,t) for o,t,_,_ in rel["terms"]})) for rel in relations)
    return {"local_image_dimension": sum(report["target_ranks"]), "joint_image_dimension": len(packet["pivots"]),
            "compatibility_dimension": len(relations), "distinct_incident_variables": len(packet["active"]),
            "supports": [{"targets": key, "relations": n} for key,n in sorted(supports.items())],
            "payload_sha256": sha256(destination.read_bytes()).hexdigest()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--charts", type=Path, required=True, nargs="+")
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--write", type=Path)
    a = p.parse_args()
    result = construct(a.charts, a.folder, a.out)
    raw = json.dumps(result, indent=2) + "\n"
    if a.write:
        a.write.write_text(raw)
    print(raw, end="")
