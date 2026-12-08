"""Check a completed rational predecessor in both original integral projections and the old modular basis."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from incoming_matrix import FAMILIES, HERE


def read_json(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def table(path, rows, columns, dtype, expected):
    raw = gzip.decompress(path.read_bytes())
    if sha256(raw).hexdigest() != expected:
        raise ValueError("Native coordinate digest changed: " + path.name)
    return np.frombuffer(raw,dtype=dtype).reshape(rows,columns)


def contract(result, coefficients, values):
    # Row tiles keep the arbitrary-precision evaluator independent of the pivot solve.
    for start in range(0,len(coefficients),64):
        c = coefficients[start:start+64]
        if any(c):
            result += fmpz_mat(1,len(c),c) * fmpz_mat(values[start:start+len(c)].tolist())
    return result


def check(free_path, solved, second, second_record):
    ranks = read_json(HERE / "data/incoming-ranks.json")
    first = read_json(HERE / "data/rational/pairings.json")
    info = read_json(second_record)
    selected = ranks["rows"]
    pivot_set = set(selected)
    free = [i for i in range(10007) if i not in pivot_set]
    if len(selected) != len(pivot_set) or len(free) != 6991:
        raise ValueError("Invalid original pivot convention")
    solution = read_json(solved / "pivot-solution.json.gz")
    report = read_json(solved / "result.json")
    if (solution["inputs"]["input"] != sha256(free_path.read_bytes()).hexdigest()
            or report["inputs"] != solution["inputs"]
            or report["solution_sha256"] != sha256((solved / "pivot-solution.json.gz").read_bytes()).hexdigest()):
        raise ValueError("Solution and free input do not match")
    free_values = list(map(Fraction, read_json(free_path)))
    pivot_denom = int(solution["denominator"],16)
    common = lcm(pivot_denom, *(x.denominator for x in free_values))
    vector = [0]*10007
    for i, v in zip(selected, solution["numerators"], strict=True):
        vector[i] = int(v,16)*(common//pivot_denom)
    for i, v in zip(free,free_values,strict=True):
        vector[i] = int(common*v)
    width = info["columns"]
    if info["shape"] != "4332" or info["sparse_middle_rank_mod_1009"] != 1869:
        raise ValueError("The second evaluation frame does not separate its middle component")
    old = np.zeros(3720,dtype=np.int64)
    first_sum = fmpz_mat(1,1851)
    second_sum = fmpz_mat(1,width)
    start = 0
    for name in FAMILIES:
        family = first["families"][name]
        n = family["rows"]
        values = vector[start:start+n]
        native = table(HERE/"data/incoming"/(name+".u16.gz"),n,3720,"<u2",ranks["families"][name]["coordinates_sha256"])
        old += np.asarray([x%1009 for x in values],dtype=np.int64) @ native
        if "numerator_sha256" in family:
            one = table(HERE/"data/rational"/(name+".i64.gz"),n,1851,"<i8",family["numerator_sha256"])
            first_sum = contract(first_sum,values,one)
        if name not in ("433-sym","442-alt"):
            two = table(second/(name+".i64.gz"),n,width,"<i8",info["families"][name]["sparse_numerator_sha256"])
            second_sum = contract(second_sum,values,two)
        start += n
    if start != len(vector) or any(old % 1009) or any(first_sum.entries()) or any(second_sum.entries()):
        raise ArithmeticError("The rational predecessor failed in the full original middle space")
    return {"source_coefficients": len(vector),"nonzero_coefficients": sum(x != 0 for x in vector),
            "integer_relation_content_bits":common.bit_length(),"original_mod_1009_zero_coordinates":len(old),
            "first_integral_zero_coordinates":1851,"second_integral_zero_coordinates":width,
            "middle_rational_dimensions":[1851,1869],"solution_sha256":report["solution_sha256"]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--free",type=Path,required=True)
    p.add_argument("--solved",type=Path,required=True)
    p.add_argument("--second",type=Path,required=True)
    p.add_argument("--second-record",type=Path,required=True)
    p.add_argument("--write",type=Path)
    args=p.parse_args()
    data = check(args.free,args.solved,args.second,args.second_record)
    out=json.dumps(data,indent=2)+"\n"
    if args.write:
        args.write.write_text(out)
    print(out,end="")
