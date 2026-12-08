"""Solve several original correction equations in the same 77639 variables over Q."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from heapq import merge
from itertools import groupby
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from action import PRIME
from eliminate import atomic, select_batches


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def write(path, value):
    raw = (json.dumps(value, separators=(",", ":")) + "\n").encode()
    atomic(path, gzip.compress(raw, compresslevel=5, mtime=0) if path.suffix == ".gz" else raw)


def relations(folder, result):
    """Yield every identity for a nonpivot and verify the ordered local certificate."""
    def order(path):
        i = int(path.name.split(".")[0])
        return result["order"] == 2 and i < 28311, i
    digest = sha256()
    seen = set(result["pivot_variables"])
    rank = result["rational_rank"]
    if len(seen) != len(result["pivot_variables"]) or len(seen) != rank:
        raise ValueError("Expected distinct native pivots")
    for path in sorted(folder.glob("[0-9]*.json.gz"), key=order):
        raw = gzip.decompress(path.read_bytes())
        block = json.loads(raw)
        if block["basis"] != result["basis_sha256"]:
            raise ValueError("Local relation uses another pivot basis")
        digest.update(raw)
        for i, d, row in block["rows"]:
            if i in seen or not 0 <= i < 77639 or len(row) != rank or d <= 0:
                raise ValueError("Invalid native relation")
            seen.add(i)
            yield i, d, row
    if digest.hexdigest() != result["relations_sha256"] or len(seen) != result["incident_source_directions"]:
        raise ValueError("The complete local relations are required")


def units(folder, result):
    pivots = result["pivot_variables"]
    for j, i in enumerate(pivots):
        row = [0] * len(pivots)
        row[j] = 1
        yield i, 1, row
    yield from relations(folder, result)


def local_interface(folder, chart, positions, start):
    """Emit this target's remaining scalar equations in increasing native variable order."""
    if not positions:
        return
    by_pivot = sorted((chart["pivot_variables"][j], k) for k,j in enumerate(positions))

    def singletons():
        for i,k in by_pivot:
            yield i, 1, [(start+k, 1)]

    def nonpivots():
        for path in sorted(folder.glob("[0-9]*.json.gz")):
            for i,d,row in read(path)["rows"]:
                terms = [(start+k,row[j]) for k,j in enumerate(positions) if row[j]]
                if terms:
                    yield i, d, terms

    yield from merge(singletons(), nonpivots(), key=lambda entry:entry[0])


def interface_batches(charts, local, width):
    streams = [local_interface(folder, chart, info["shared_pivot_positions"], info["offset"])
               for (folder, chart),info in zip(charts, local, strict=True)]
    keys, rows, residues = [], [], []
    for i, group in groupby(merge(*streams, key=lambda entry:entry[0]), key=lambda entry:entry[0]):
        terms = list(group)
        den = lcm(*(d for _,d,_ in terms))
        row = [0] * width
        for _,d,entries in terms:
            for j,v in entries:
                row[j] = v * (den // d)
        inv = pow(den, -1, PRIME)
        keys.append(i)
        rows.append((den,row))
        residues.append([v % PRIME * inv % PRIME for v in row])
        if len(keys) == 32:
            yield keys, rows, np.asarray(residues, dtype=np.int64)
            keys, rows, residues = [], [], []
    if keys:
        yield keys, rows, np.asarray(residues, dtype=np.int64)


def check_image(batches, nums, cols, rhs):
    """Saturate the modular lower bound by checking the missing columns over Q."""
    chosen = set(cols)
    other = [j for j in range(len(rhs)) if j not in chosen]
    if not other:
        return
    if not cols:
        if any(rhs) or any(any(row) for _, rows, _ in batches for _,row in rows):
            raise ArithmeticError("The residual system needs a different rational minor")
        return
    square = fmpz_mat([[row[j] for j in cols] for row in nums])
    omitted = fmpz_mat([[row[j] for j in other] for row in nums])
    coefficient, den = square.solve(omitted).numer_denom()

    def check(rows):
        left = fmpz_mat([[row[j] for j in cols] for row in rows])
        right = fmpz_mat([[row[j] for j in other] for row in rows])
        if left * coefficient != den * right:
            raise ArithmeticError("A column or the affine source is outside the rational image")

    common = lcm(*(v.denominator for v in rhs))
    check([[int(v*common) for v in rhs]])
    for _,rows,_ in batches:
        check([row for _,row in rows])


def build(folders, output, classical_only=False):
    charts = [(folder, read(folder / "result.json")) for folder in folders]
    keys = [(chart["order"], chart["target"]) for _,chart in charts]
    if not keys or len(set(keys)) != len(keys):
        raise ValueError("Supply distinct original target equations")
    if any(c["classical_only"] != classical_only or (classical_only and c["order"] != 2)
           for _,c in charts):
        raise ValueError("Classical-only and coupled charts require separate solves")
    membership = Counter()
    for folder, chart in charts:
        membership.update(i for i,_,_ in units(folder, chart))
    if classical_only and any(i < 28311 for i in membership):
        raise ValueError("The classical second map contains a first-correction variable")
    direct, rhs, local = [], [], []
    for folder, chart in charts:
        pivots = chart["pivot_variables"]
        shared = [j for j,i in enumerate(pivots) if membership[i] > 1]
        direct.extend(i for i in pivots if membership[i] == 1)
        local.append({"order":chart["order"], "target":chart["target"], "rank":len(pivots),
                      "offset":len(rhs), "shared_pivot_positions":shared,
                      "result_sha256":sha256((folder / "result.json").read_bytes()).hexdigest()})
        rhs.extend(Fraction(chart["particular_pivot_numerators"][j], chart["particular_denominator"])
                   for j in shared)
    width = len(rhs)
    def rows():
        return interface_batches(charts, local, width)
    selected, cols, nums, dens, determinant = select_batches(rows(), width, stop_when_full=True)
    check_image(rows(), nums, cols, rhs)
    pivots = sorted(set(direct) | set(selected))
    if len(pivots) != len(direct) + len(selected):
        raise ArithmeticError("The local and shared eliminations reused a pivot")
    output.mkdir(parents=True, exist_ok=True)
    packet = {"local":local, "active":sorted(membership), "pivots":pivots,
              "interface_pivots":selected, "interface_minor_columns":cols,
              "pivot_numerators":[[row[j] for j in cols] for row in nums], "pivot_denominators":dens}
    path = output / "chart.json.gz"
    write(path, packet)
    report = {"targets":[list(k) for k in keys], "target_ranks":[c["rank"] for c in local],
              "distinct_incident_variables":len(membership), "shared_variables":sum(n>1 for n in membership.values()),
              "single_target_pivots":len(direct), "remaining_scalar_equations":width,
              "remaining_rational_rank":len(selected), "remaining_minor_mod_1000033":determinant,
              "joint_rational_rank":len(pivots), "active_free_variables":len(membership)-len(pivots),
              "native_free_variables":77639-len(pivots), "stored_interface_entries":len(cols)**2,
              "chart_bytes":path.stat().st_size, "chart_sha256":sha256(path.read_bytes()).hexdigest()}
    if classical_only:
        report.update(classical_only=True, native_free_variables=49328-len(pivots))
    write(output / "result.json", report)
    return report


def pivot_values(pivots, particular, source, values, prime):
    """Evaluate the affine pivot equations by streamed row contractions."""
    den, rhs = particular
    if prime:
        dtype = np.int64 if prime * prime < 2**63 else object
        total = np.asarray([v % prime for v in rhs], dtype=dtype) * pow(den, -1, prime) % prime
        for i, d, row in source:
            c = int(values.get(i, 0)) % prime
            if c:
                scale = c * pow(d, -1, prime) % prime
                total = (total - scale * np.asarray([v % prime for v in row], dtype=dtype)) % prime
        return dict(zip(pivots, map(int, total), strict=True))
    total = np.asarray(rhs, dtype=object)
    for i, d, row in source:
        c = Fraction(values.get(i, 0))
        if c:
            term_den = d * c.denominator
            factor = term_den // gcd(term_den, den)
            if factor != 1:
                total *= factor
                den *= factor
            total -= (c.numerator * (den // term_den)) * np.asarray(row, dtype=object)
    return dict(zip(pivots, (Fraction(v, den) for v in total), strict=True))


def solve_interface(packet, rhs, modulus):
    if not packet["interface_pivots"]:
        return {}
    entries = packet["pivot_numerators"]
    denom = packet["pivot_denominators"]
    rhs = [rhs[j] for j in packet["interface_minor_columns"]]
    matrix = fmpz_mat(entries).transpose()
    if modulus is None:
        common = lcm(*(v.denominator for v in rhs))
        column = fmpz_mat([[int(common*v)] for v in rhs])
        num, d = matrix.solve(column).numer_denom()
        values = [Fraction(int(num[j,0])*s, int(d)*common) for j,s in enumerate(denom)]
    else:
        power = 1
        while power < modulus:
            power *= PRIME
        if power != modulus or modulus == 1:
            raise ValueError("Expected a positive power of the native production prime")
        reduced = nmod_mat([[int(v) % PRIME for v in row] for row in matrix.tolist()], PRIME)
        inverse = reduced.inv()
        values = [0] * len(rhs)
        precision = 1
        residual = rhs
        while precision < modulus:
            digit = inverse * nmod_mat([[int(v) % PRIME] for v in residual], PRIME)
            values = [x + precision*int(digit[j,0]) for j,x in enumerate(values)]
            precision *= PRIME
            if precision < modulus:
                image = matrix * fmpz_mat([[x] for x in values])
                residual = []
                for j,b in enumerate(rhs):
                    q,r = divmod(int(b)-int(image[j,0]), precision)
                    if r:
                        raise ArithmeticError("The previous lifting digit has a nonzero residual")
                    residual.append(q)
        values = [v*s % modulus for v,s in zip(values,denom,strict=True)]
    return dict(zip(packet["interface_pivots"],values,strict=True))


def recover(folders, output, free, prime=None):
    path = output / "chart.json.gz"
    report = read(output / "result.json")
    if sha256(path.read_bytes()).hexdigest() != report["chart_sha256"]:
        raise ValueError("Joined chart and receipt differ")
    packet = read(path)
    pivots = set(packet["pivots"])
    first = 28311 if report.get("classical_only") else 0
    if pivots & free.keys() or any(not first <= i < 77639 for i in free):
        raise ValueError("Prescribe only original, nonpivot variable indices")
    values = dict(free)
    if prime is not None:
        values = {i:int(v) % prime for i,v in free.items()}
        if any(int(v) != v for v in free.values()):
            raise ValueError("Supply integer residues in a modular solve")
    components, rhs = [], []
    for folder, info in zip(folders, packet["local"], strict=True):
        if sha256((folder / "result.json").read_bytes()).hexdigest() != info["result_sha256"]:
            raise ValueError("The selected target equations changed")
        chart = read(folder / "result.json")
        indices = chart["pivot_variables"]
        particular = chart["particular_denominator"], chart["particular_pivot_numerators"]
        shared = info["shared_pivot_positions"]
        if shared:
            def restricted():
                for i,d,row in relations(folder, chart):
                    if i in values:
                        yield i,d,[row[j] for j in shared]
            keys = [indices[j] for j in shared]
            part = particular[0], [particular[1][j] for j in shared]
            solved = pivot_values(keys, part, restricted(), values, prime)
            rhs.extend(solved[i] - values.get(i,0) for i in keys)
        components.append((folder, indices, chart, particular, shared))
    values.update(solve_interface(packet, rhs, prime))
    for folder,indices,chart,particular,shared in components:
        local = pivot_values(indices, particular, relations(folder, chart), values, prime)
        if any(local[indices[j]] != values.get(indices[j],0) for j in shared):
            raise ArithmeticError("A shared original variable violates a local equation")
        values.update(local)
    return values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--charts", nargs="+", required=True, type=Path)
    parser.add_argument("--folder", type=Path, required=True)
    commands = parser.add_subparsers(dest="command", required=True)
    build_cmd = commands.add_parser("build")
    build_cmd.add_argument("--classical-only", action="store_true",
                           help="Use only the second correction in all supplied equations")
    run = commands.add_parser("solve")
    run.add_argument("--free", type=Path, required=True, help="JSON object of original free indices and rational strings")
    run.add_argument("--modulus", type=int, help="A positive power of 1000033 for a modular solve")
    run.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "build":
        print(json.dumps(build(args.charts, args.folder, args.classical_only), indent=2))
    else:
        free = {int(i):Fraction(x) for i, x in read(args.free).items()}
        vector = recover(args.charts, args.folder, free, args.modulus)
        write(args.out, {str(i):str(v) for i,v in sorted(vector.items()) if v})
