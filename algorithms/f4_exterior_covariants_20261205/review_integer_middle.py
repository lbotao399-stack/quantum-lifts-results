"""Replay the integral middle frame from forward trace words and individual Albert permutations."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from incoming_matrix import MIDDLE
from literal_graphs import flags_with_holes
from review_integer_graphs import dot, open_colour, ordered_columns, point, tensors
from review_integer_traces import compile_rows, flags, ordered_values


def graph_values(records, heights, fields):
    native, _, bases = tensors()
    record = records[0]
    lower, upper, denominator = bases[record["width"]]
    slots = record.get("slots", ())
    mode = record.get("spectator", "")
    sides = [tuple(csr_matrix(x.T) for x in fields), tuple(csr_matrix(x) for x in fields)]
    values = np.zeros((len(records), 52), dtype=object)
    for selected, remaining, phase in flags_with_holes(heights, tuple(slots)):
        first = [fields[i] for i in selected]
        left = ordered_columns(lower, record["left"], sides[0], remaining)
        right = ordered_columns(upper, record["right"], sides[1], remaining)
        factor = phase * (dot(first[0].T, first[1]) if mode in ("gram", "gram_test") else 1)
        if not factor:
            continue
        for j, rec in enumerate(records):
            join = rec["join"]
            aligned = right.transpose(np.argsort(join))
            if mode in ("test1", "gram_test"):
                gram = native.reshape(52, 676) @ first[-1].T.ravel()
                values[j] += factor * dot(left, aligned) * gram.astype(object)
            elif mode in ("", "gram"):
                values[j] += factor * open_colour(left, aligned, join[rec["arm"]], native)
            else:
                raise ValueError("Unknown middle graph insertion " + mode)
    return (4 * 81 // denominator) * values


def run(kind, frame, detector, checkpoint, component=0):
    shape = ("4431", "4332")[component]
    bank = json.loads(gzip.decompress((MIDDLE / f"middle-{shape}.json.gz").read_bytes()))
    certificate = json.loads(gzip.decompress(detector.read_bytes()))
    columns = np.array(certificate["point_colour_columns"])
    raw = gzip.decompress(frame.read_bytes())
    digest = sha256(raw).hexdigest()
    if certificate["table_sha256"] != digest:
        raise ArithmeticError("The integral frame and detector do not refer to the same table")
    ref = np.frombuffer(raw, dtype="<i8").reshape(len(bank["recipes"]), len(columns))
    heights = tuple(bank["heights"])
    highest = tuple(tuple(range(n)) for n in heights)
    labels, signs = flags({highest + ((),): 4})
    native, _, _ = tensors()
    groups = defaultdict(list)
    for i, row in enumerate(bank["recipes"]):
        if kind == "traces" and "traces" in row:
            tail, others = row["traces"]
            groups[len(tail), tuple(map(len, others))].append(i)
        if kind == "graphs" and "width" in row:
            key = {k: v for k, v in row.items() if k not in ("join", "arm")}
            groups[json.dumps(key, sort_keys=True)].append(i)
    chunks = [ids[s:s+24] for ids in groups.values() for s in range(0, len(ids), 24)]
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {
        "frame_sha256": digest, "kind": kind, "groups": 0, "rows": 0}
    if saved["frame_sha256"] != digest or saved["kind"] != kind:
        raise ArithmeticError("The middle replay checkpoint is for different inputs")
    for k in range(saved["groups"], len(chunks)):
        ids = chunks[k]
        rows = [bank["recipes"][i] for i in ids]
        plans = compile_rows(rows, labels, signs, sum(heights), False, 0, middle=True) if kind == "traces" else []
        for j in np.unique(columns // 52):
            select = np.flatnonzero(columns // 52 == j)
            fields, _, _ = point(certificate["first_seed"] + int(j))
            if kind == "traces":
                values = np.zeros((len(ids), 52), dtype=object)
                for plan in plans:
                    values += 81 * ordered_values(plan, fields, native).astype(object)
            else:
                values = graph_values(rows, heights, fields)
            if not np.array_equal(values[:, columns[select] % 52], ref[np.ix_(ids, select)]):
                raise ArithmeticError(("Independent middle evaluation failed", kind, k, int(j)))
        saved.update(groups=k+1, rows=saved["rows"]+len(ids))
        saved["entries"] = saved["rows"] * len(columns)
        tmp = checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved) + "\n")
        tmp.replace(checkpoint)
    print(saved, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--kind", choices=("traces", "graphs"), required=True)
    ap.add_argument("--frame", type=Path, required=True)
    ap.add_argument("--detector", type=Path, required=True)
    ap.add_argument("--checkpoint", type=Path, required=True)
    ap.add_argument("--component", type=int, choices=(0, 1), default=0)
    args = ap.parse_args()
    run(args.kind, args.frame, args.detector, args.checkpoint, args.component)
