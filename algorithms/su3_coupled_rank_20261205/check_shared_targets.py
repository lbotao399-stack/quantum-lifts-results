"""Test the joint chart against the uneliminated native maps and the original production vector."""
import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from math import lcm
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from action import PRIME
from check_projection import indices, native_digest
from contracted import load_vector
from eliminate import directions
from shared_targets import read, recover


def original_targets(package, reference, actions, right, report, pivots, vector):
    offsets = {kind:indices(package, 2, kind) for kind in ("first", "second_Q0", "second_Q1")}
    where = {i:j for j, i in enumerate(pivots)}
    denominator = lcm(*(x.denominator for x in vector.values()))
    integer = {i:int(denominator * v) for i, v in vector.items() if v}
    native = {(t["equation"], t["target"]):t for t in read(reference)["targets"]}
    square_rows = []
    receipts = []
    for order, target in report["targets"]:
        meta = native[order, target]
        width = meta["coordinates"]
        rhs = read(right / f"su3-rhs-{order}-{target}.json.gz")
        if (rhs["order"], rhs["target"], rhs["width"]) != (order, target, width):
            raise ValueError("Incorrect original right-hand side")
        rhs_d, rhs_nums = rhs["denominator"], rhs["numerators"]
        if native_digest([(rhs_d, rhs_nums)], (width,)) != meta["rhs_sha256"]:
            raise ValueError("The local right-hand side changed sign or coordinate frame")
        rows = np.zeros((len(pivots), width), dtype=np.uint32)
        total = fmpz_mat(1, width)
        divisor = 1
        matrices = [m for m in meta["matrices"]
                    if not report.get("classical_only") or m[0] == "second_Q0"]
        for kind, source, t, n, ncols, checksum in matrices:
            if (t,ncols) != (target,width):
                raise ValueError("Incorrect native incident block")
            folder = actions / f"e{order}_t{t:02}_{kind}_{source:02}"
            header = BytesIO()
            np.lib.format.write_array_header_1_0(header, {"descr":"<u4", "fortran_order":False, "shape":(n,width)})
            digest = sha256(header.getvalue())
            count = 0
            for path in sorted(folder.glob("[0-9]*.json.gz")):
                chunk = read(path)
                data = chunk["rows"]
                if count != chunk["inputs"]["first"] or count + len(data) != chunk["inputs"]["stop"]:
                    raise ArithmeticError("Missing or overlapping original rows")
                base = offsets[kind][source] + count
                local_den = lcm(*(d for d, nums in data))
                combined = lcm(divisor, local_den)
                total *= combined // divisor
                divisor = combined
                coeffs = []
                nums = []
                for j, (d, row) in enumerate(data, base):
                    mod = np.asarray([v % PRIME * pow(d,-1,PRIME) % PRIME for v in row], dtype="<u4")
                    digest.update(mod.tobytes())
                    if j in where:
                        rows[where[j]] = mod
                    if j in integer:
                        nums.append(row)
                        coeffs.append(integer[j] * (divisor // d))
                if nums:
                    total += fmpz_mat([coeffs]) * fmpz_mat(nums)
                count += len(data)
            if count != n or digest.hexdigest() != checksum:
                raise ArithmeticError("Original production action digest or row count differs")
        if rhs_d * total != (denominator * divisor) * fmpz_mat([rhs_nums]):
            raise ArithmeticError(f"Nonzero original rational residual in equation {order}, target {target}")
        square_rows.append(rows)
        receipts.append({"order":order, "target":target, "zero_rational_residuals":width,
                         "verified_production_matrices":len(matrices)})
    joined = nmod_mat(np.hstack(square_rows).tolist(), PRIME)
    echelon, rank = joined.rref()
    if rank != len(pivots):
        raise ArithmeticError("The joined native pivot columns are dependent")
    cols = directions(echelon, rank)
    minor = nmod_mat([[joined[i,j] for j in cols] for i in range(rank)], PRIME)
    determinant = int(minor.det())
    if not determinant:
        raise ArithmeticError("Native determinant vanished")
    return receipts, determinant


def verify(package, reference, archive, actions, right, charts, folder):
    report, packet = read(folder/"result.json"), read(folder/"chart.json.gz")
    active, pivots = set(packet["active"]), packet["pivots"]
    free = sorted(active - set(pivots))
    if not report.get("classical_only"):
        original, pin = load_vector(archive, None)
        given = {i:int(original[i]) for i in free}
        restored = recover(charts, folder, given, PRIME)
        if any(restored.get(i,0) != int(original[i]) for i in active):
            raise ArithmeticError("Masked native production coordinates failed to reconstruct")
    # Prescribe every active free coordinate, including all shared nonpivot coordinates.
    given = {i:Fraction((-1)**(i%2)*(1+i%11), 1+i%7) for i in free}
    solution = recover(charts, folder, given)
    if any(solution[i] != v for i,v in given.items()):
        raise ArithmeticError("The rational solve changed a prescribed coefficient")
    receipts, minor = original_targets(package, reference, actions, right, report, pivots, solution)
    digest = sha256()
    for i in sorted(active):
        digest.update(f"{i} {solution.get(i,0)}\n".encode())
    result = {"targets":receipts, "rational_rank":len(pivots), "native_minor_mod_1000033":minor,
              "native_free_coordinates_tested":len(free),
              "active_nonzero_rational_values":sum(bool(solution[i]) for i in active),
              "rational_vector_sha256":digest.hexdigest()}
    if report.get("classical_only"):
        def residue(x):
            return x.numerator * pow(x.denominator, -1, PRIME) % PRIME
        restored = recover(charts, folder, {i:residue(v) for i,v in given.items()}, PRIME)
        if any(restored.get(i,0) != residue(solution[i]) for i in active):
            raise ArithmeticError("The modular classical solve differs from the rational vector")
        result.update(classical_only=True, modular_coordinates_checked=len(active))
    else:
        result.update(production_vector_sha256=pin, masked_production_coordinates_reconstructed=len(pivots),
                      nonzero_masked_values=sum(int(original[i])!=0 for i in pivots))
    return result


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("package", "reference", "archive", "actions", "rhs", "folder"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--charts",nargs="+",type=Path,required=True)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    result=verify(a.package,a.reference,a.archive,a.actions,a.rhs,a.charts,a.folder)
    out=json.dumps(result,indent=2)+"\n"
    if a.write:
        a.write.write_text(out)
    print(out,end="")
