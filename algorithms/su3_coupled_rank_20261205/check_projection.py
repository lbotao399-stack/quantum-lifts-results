"""Independently substitute the exported rational particular vector and every free direction."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import lcm
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np


PRIME = 1000033


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def native_digest(rows, shape):
    data = BytesIO()
    np.lib.format.write_array_header_1_0(data, {"descr":"<u4","fortran_order":False,"shape":shape})
    digest = sha256(data.getvalue())
    for denominator, numerators in rows:
        scale = pow(denominator,-1,PRIME)
        digest.update(np.asarray([int(x)%PRIME*scale%PRIME for x in numerators],dtype="<u4").tobytes())
    return digest.hexdigest()


def indices(package, order, kind):
    runtime = package/"runtime/work/sp3-native.nosync"
    first = read(runtime/"su3_correction_profiles_v1.json")["sources"]
    second = read(runtime/"su3_second_correction_profiles_v1.json")["sources"]
    start = sum(row["dimension"] for row in first) if kind == "second_Q0" else 0
    blocks = {}
    for row in second if kind == "second_Q0" else first:
        blocks[row["index"]] = start
        start += row["dimension"]
    return blocks


def verify(package, reference, inputs, rhs_path, solutions):
    rhs = read(rhs_path)
    result = read(solutions/"result.json")
    order, target = rhs["order"], rhs["target"]
    original = next(x for x in read(reference)["targets"] if (x["equation"],x["target"]) == (order,target))
    if (order,target,rhs["width"],rhs["dimension"]) != (result["order"],result["target"],result["evaluation_coordinates"],result["target_dimension"]):
        raise ValueError("Right-hand side and projected solve refer to different spaces")
    rhs_row = [rhs["denominator"],rhs["numerators"]]
    if native_digest([rhs_row],(rhs["width"],)) != original["rhs_sha256"]:
        raise ArithmeticError("The particular right-hand side failed its original vector digest")
    sources = {}
    for kind, source, j, n, width, digest in original["matrices"]:
        if result["classical_only"] and kind == "second_Q1":
            continue
        folder = inputs/f"e{order}_t{target:02}_{kind}_{source:02}"
        offset = indices(package,order,kind)[source]
        rows = []
        for f in sorted(folder.glob("[0-9]*.json.gz")):
            block = read(f)
            if block["inputs"]["first"] != len(rows) or block["inputs"]["stop"] != len(rows)+len(block["rows"]):
                raise ValueError("Discontinuous action archive")
            rows.extend(block["rows"])
        if n != len(rows) or j != target or native_digest(rows,(n,width)) != digest:
            raise ArithmeticError("A native incident block differs from the production matrix")
        for i,row in enumerate(rows,offset):
            if i in sources:
                raise ValueError("Duplicate source variable")
            sources[i] = row
    pivots = result["pivot_variables"]
    cols = result["pivot_evaluations"]
    if (len(set(pivots)) != len(pivots) or len(set(cols)) != len(pivots)
            or len(pivots) != result["rational_rank"] or len(cols) != len(pivots)):
        raise ValueError("Invalid projected minor")
    den = lcm(*(sources[i][0] for i in pivots))
    scaled = [[(den//sources[i][0])*x for x in sources[i][1]] for i in pivots]
    basis = fmpz_mat(scaled)
    inv = pow(den,-1,PRIME)
    if int(nmod_mat([[v[j]%PRIME*inv%PRIME for j in cols] for v in scaled],PRIME).det()) != result["minor_mod_1000033"]:
        raise ArithmeticError("Production minor failed an independent determinant")
    def check_rows(pairs):
        rows = fmpz_mat([c for _,_,c in pairs]) * basis
        for k,(native,d,_) in enumerate(pairs):
            native_d, native_nums = native
            if d <= 0 or any(rows[k,j]*native_d != d*den*v for j,v in enumerate(native_nums)):
                raise ArithmeticError("A rational solution has a nonzero original-coordinate residual")
    check_rows([(rhs_row,result["particular_denominator"],result["particular_pivot_numerators"])])
    free = set(sources)-set(pivots)
    verified = set()
    digest = sha256()
    first_size = indices(package,2,"second_Q0")[0]
    def source_order(path):
        i = int(path.name.split(".")[0])
        return (order == 2 and i < first_size, i)
    for f in sorted(solutions.glob("[0-9]*.json.gz"),key=source_order):
        block = read(f)
        digest.update(gzip.decompress(f.read_bytes()))
        pairs = []
        for i,denominator,coeffs in block["rows"]:
            if i not in free or i in verified or len(coeffs) != len(pivots):
                raise ValueError("Incorrect or duplicate free coordinate")
            pairs.append((sources[i],denominator,coeffs))
            verified.add(i)
        if pairs:
            check_rows(pairs)
    if (verified != free or digest.hexdigest() != result["relations_sha256"]
            or len(free) != result["homogeneous_relations"] or len(sources) != result["incident_source_directions"]):
        raise ArithmeticError("Incomplete projected solution chart")
    return {"order":order,"target":target,"classical_only":result["classical_only"],
            "native_source_directions":len(sources),"rational_rank":len(pivots),
            "free_directions":len(verified),"tested_coordinates":rhs["width"],
            "homogeneous_zero_entries":len(verified)*rhs["width"],"particular_zero_entries":rhs["width"],
            "nonzero_rhs_coordinates":sum(v != 0 for v in rhs["numerators"]),
            "minimum_denominator_of_particular":lcm(*(Fraction(v,result["particular_denominator"]).denominator
                                                      for v in result["particular_pivot_numerators"])),
            "production_minor_mod_1000033":result["minor_mod_1000033"],
            "production_rhs_sha256":original["rhs_sha256"],"relations_sha256":digest.hexdigest()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("package","reference","inputs","rhs","solutions"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--write",type=Path)
    args = p.parse_args()
    report = verify(args.package,args.reference,args.inputs,args.rhs,args.solutions)
    out=json.dumps(report,indent=2)+"\n"
    if args.write:
        args.write.write_text(out)
    print(out,end="")
