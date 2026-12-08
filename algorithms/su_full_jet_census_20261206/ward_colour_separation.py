"""Solve or replay the native two-input Ward equations on separating colour tensors."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from degree_ten_census import digest, read
from four_colour_reverse_ward import traceless_basis
from reverse_taylor_bound import INPUTS, operators


def separating_inputs(colour, n):
    units = [(i, j) for i in range(n) for j in range(n) if i != j]
    x, y, z, t = (units.index(pair) for pair in ((0, 1), (1, 2), (2, 1), (1, 0)))

    def tree(i, j, k, l):
        return sum(a * colour.metric[u][v] * b for u, a in colour.bracket[i][j].items()
                   for v, b in colour.bracket[k][l].items())

    rows = [[tree(x, y, i, j), tree(x, i, y, j), tree(x, j, y, i)] for i, j in ((z, t), (t, z))]
    # Trace of ad(x) ad(t) on the full traceless algebra.
    unary = sum(value * colour.bracket[x][j].get(i, 0) for i in colour.indices
                for j, value in colour.bracket[t][i].items())
    det = rows[0][0] * rows[1][1] - rows[1][0] * rows[0][1]
    if unary != 2*n or rows != [[1, 0, -1], [-1, -1, 0]] or det != -1:
        raise ArithmeticError("The native trace and bracket do not separate the two tree tensors")
    # Input tokens are coordinate functions. Raising their labels t,z with
    # the supplied inverse trace metric gives x,y.
    for token, raised in ((t, x), (z, y)):
        if any(v != int(i == raised) for i, v in enumerate(colour.inverse[token])):
            raise ArithmeticError("The native dual matrix unit differs")
    return (t, z), dict(adjoint_trace=unary, four_leg_evaluations=rows, determinant=det)


def run(repository, n, degree, packet):
    ops = operators(repository)
    colour = traceless_basis(ops, n)
    (a, b), separation = separating_inputs(colour, n)
    values = None
    if packet is not None:
        record = read(packet)
        if (record["input_sha256"] != INPUTS or (record["degree"], record["spin"], record["flavour"])
                != (degree, 0, 1)):
            raise ValueError("The coefficient packet has a different Ward problem")
        values = ops.decode(record["coefficients"])
        if json.dumps(ops.encode(values)) != json.dumps(record["coefficients"]):
            raise ValueError("Invalid or duplicate rational coefficients")

    counts = [0, 0]
    def words():
        for index, word in enumerate(ops.examples(degree, (a,), ((a, b),))):
            if index % 128 == 0:
                ops.canonical.cache_clear()
            counts[len(word)-1] += 1
            yield word

    rows, rank, solved = ops.system(ops.Ward(colour, 0, 1), words(), values)
    result = dict(colours=n, degree=degree, spin=0, flavour=1, input_sha256=INPUTS,
                  colour_separation=separation, single_and_pair_words=counts, equations=rows)
    if packet is None:
        result.update(rank=rank, coefficients=ops.encode(solved))
    else:
        encoded = json.dumps(record["coefficients"], separators=(",", ":")).encode()
        result.update(packet_sha256=digest(packet), coefficient_sha256=sha256(encoded).hexdigest())
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--colours", type=int, choices=(3, 4), required=True)
    p.add_argument("--degree", type=int, required=True)
    p.add_argument("--coefficients", type=Path, help="Replay this packet in place of solving")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    if not __debug__ or args.degree < 1:
        p.error("Enable native assertions and give a positive Taylor degree")
    result = run(args.repository.resolve(), args.colours, args.degree, args.coefficients)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The colour-separated Ward receipt differs")
    print(result["single_and_pair_words"], result["equations"], result.get("rank", "replayed"), flush=True)
