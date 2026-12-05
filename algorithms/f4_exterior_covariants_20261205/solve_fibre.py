"""Evaluate the complete rational predecessor kernel at prescribed free coordinates."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from homogeneous import indices
from incoming_matrix import FAMILIES, matrix
from integral_solutions import FIRST_COMPONENT, RANKS, evaluate_rows, read_array


def save(path, record):
    raw = json.dumps(record, separators=(",", ":")).encode()
    temp = path.with_suffix(".writing")
    temp.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
    temp.replace(path)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def weighted_sum(weights, values):
    """Compute one integral vector by exact row action, including large input coefficients."""
    if len(weights) != len(values):
        raise ValueError("Coefficient and row counts differ")
    bound = sum(map(abs, weights)) * max(abs(int(values.min(initial=0))), abs(int(values.max(initial=0))))
    if bound < 2**62 and max(map(abs, weights), default=0) < 2**62:
        return (np.asarray(weights, dtype=np.int64) @ values).tolist()
    total = fmpz_mat(1, values.shape[1])
    for start in range(0, len(weights), 64):
        coeff = weights[start:start+64]
        if any(coeff):
            total += fmpz_mat([coeff]) * fmpz_mat(values[start:start+len(coeff)].tolist())
    return [int(x) for x in total.entries()]


def add_block(total, weights, positions, values):
    part = weighted_sum(weights, values)
    for i, v in zip(positions, part, strict=True):
        total[i] += v


def solve_pivots(pivots, rhs, scale):
    """Return coefficients with row action rhs/scale on the injective integral minor."""
    if scale <= 0 or len(rhs) != pivots.shape[1]:
        raise ValueError("Invalid rational pivot equation")
    if not any(rhs):
        return [Fraction(0)]*len(pivots)
    row_gcd = np.gcd.reduce(pivots,axis=1)
    primitive = pivots // row_gcd[:,None]
    col_gcd = np.asarray([gcd(int(a),b) for a,b in zip(np.gcd.reduce(primitive,axis=0),rhs,strict=True)])
    values = [v//int(c) for v,c in zip(rhs,col_gcd,strict=True)]
    square = fmpz_mat((primitive // col_gcd).T.tolist())
    solution = square.solve(fmpz_mat(len(rhs),1,values))
    return [Fraction(int(v.numerator),int(v.denominator)*int(c)*scale)
            for v,c in zip(solution.entries(),row_gcd,strict=True)]


def run(folder, free_path, output):
    frame = json.loads((folder / "frame.json").read_bytes())
    ranks = json.loads(RANKS.read_bytes())
    selected, _, free = indices(ranks)
    if frame["pivot_row_indices_sha256"] != sha256(selected.astype("<i4").tobytes()).hexdigest():
        raise ArithmeticError("Unexpected pivot row order")
    contract = {"input": sha256(free_path.read_bytes()).hexdigest(),
                "frame": sha256((folder / "frame.json").read_bytes()).hexdigest(),
                "ranks": sha256(RANKS.read_bytes()).hexdigest()}
    args = list(map(Fraction, json.loads(free_path.read_bytes())))
    if len(args) != len(free):
        raise ValueError("Supply one rational number for each of the 6991 free predecessors in increasing order")
    common = lcm(*(v.denominator for v in args))
    coeff = [0] * (len(free) + len(selected))
    for i, v in zip(free, args, strict=True):
        coeff[i] = int(common*v)
    output.mkdir(parents=True, exist_ok=True)
    pins = json.loads((FIRST_COMPONENT / "pairings.json").read_bytes())["families"]
    width = len(frame["first_indices"])
    if width + len(frame["second_point_colour_indices"]) != len(selected):
        raise ArithmeticError("Incomplete integral image frame")
    total = [0] * len(selected)
    start = 0
    for name in FAMILIES:
        n = pins[name]["rows"]
        checkpoint = output / (name + ".json.gz")
        if checkpoint.exists():
            saved = load(checkpoint)
            if saved["inputs"] != contract or saved["family"] != name or len(saved["values"]) != len(selected):
                raise ValueError("Incompatible family checkpoint")
            total = [a+int(b,16) for a,b in zip(total,saved["values"],strict=True)]
        else:
            subtotal = [0] * len(selected)
            weights = coeff[start:start+n]
            if "numerator_sha256" in pins[name]:
                values = read_array(FIRST_COMPONENT / (name+".i64.gz"), n, 1851, pins[name]["numerator_sha256"])
                add_block(subtotal, weights, range(width), values[:, frame["first_indices"]])
            if name in frame["second_sha256"]:
                values = read_array(folder / (name+".i64.gz"), n, len(selected)-width, frame["second_sha256"][name])
                add_block(subtotal, weights, range(width,len(selected)), values)
            save(checkpoint, {"inputs":contract,"family":name,"values":list(map(hex,subtotal))})
            total = [a+b for a,b in zip(total,subtotal,strict=True)]
        start += n
    if start != len(coeff):
        raise ArithmeticError("Incomplete native predecessor inventory")
    print("Accumulated all", len(free), "free coordinates", flush=True)
    pivots = evaluate_rows(selected, folder, frame)
    if int(matrix(pivots % 1009).det()) != frame["minor_mod_1009"] or not frame["minor_mod_1009"]:
        raise ArithmeticError("The selected integral image frame is singular or changed")
    path = output / "pivot-solution.json.gz"
    if path.exists():
        saved = load(path)
        if saved["inputs"] != contract:
            raise ValueError("Incompatible rational solution checkpoint")
        den = int(saved["denominator"], 16)
        nums = [int(v, 16) for v in saved["numerators"]]
    else:
        print("Solving",len(pivots),"rational pivot equations",flush=True)
        entries = solve_pivots(pivots,[-v for v in total],common)
        den = lcm(*(v.denominator for v in entries))
        nums = [int(den*v) for v in entries]
        save(path, {"inputs":contract,"denominator":hex(den),"numerators":list(map(hex,nums))})
    if den <= 0 or len(nums) != len(selected):
        raise ValueError("Malformed particular solution")
    checked = weighted_sum(nums, pivots)
    if any(common*a + den*b for a,b in zip(checked,total,strict=True)):
        raise ArithmeticError("The rational homogeneous solution has a nonzero residual")
    report = {"inputs":contract,"free_rows":len(free),"nonzero_free":sum(v != 0 for v in args),
              "pivot_rows":len(selected),"nonzero_pivots":sum(v != 0 for v in nums),
              "pivot_common_denominator_bits":den.bit_length(),"minor_mod_1009":frame["minor_mod_1009"],
              "zero_integral_residuals":len(checked),"solution_sha256":sha256(path.read_bytes()).hexdigest()}
    dest = output / "result.json"
    temp = dest.with_suffix(".writing")
    temp.write_text(json.dumps(report,indent=2)+"\n")
    temp.replace(dest)
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--frame", type=Path, required=True)
    p.add_argument("--free", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    run(a.frame, a.free, a.out)
