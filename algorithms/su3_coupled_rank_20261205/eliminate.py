"""Eliminate a complete projected production equation over Q and certify every homogeneous relation."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mat, nmod_mat
import numpy as np

from action import PRIME


def directions(reduced, rank):
    result = []
    for j in range(reduced.ncols()):
        if len(result) == rank:
            break
        if reduced[len(result), j]:
            result.append(j)
    if len(result) != rank:
        raise ArithmeticError("Missing row-reduction pivot")
    return result


def inventory(package, folder, controls, order, target, classical_only):
    runtime = package/"runtime/work/sp3-native.nosync"
    first = json.loads((runtime/"su3_correction_profiles_v1.json").read_bytes())
    second = json.loads((runtime/"su3_second_correction_profiles_v1.json").read_bytes())
    plans = {"first":first, "second_Q0":second,
             "second_Q1":json.loads((runtime/"su3_second_quantum_profiles_v1.json").read_bytes())}
    first_size = sum(s["dimension"] for s in first["sources"])
    active = []
    for kind, i, j, n, width, digest in controls["matrices"]:
        if kind == "second_Q1" and classical_only:
            continue
        plan = plans[kind]
        expected = plan["sources"][i]
        if (j != target or expected["dimension"] != n or target not in expected["targets"]
                or width != controls["coordinates"]):
            raise ValueError("The production incidence record changed")
        offset = sum(source["dimension"] for source in plan["sources"][:i])
        if kind == "second_Q0":
            offset += first_size
        directory = folder/f"e{order}_t{target:02}_{kind}_{i:02}"
        receipt = json.loads((directory/"verified.json").read_bytes())
        if (receipt["production_npy_sha256"] != digest or receipt["rows"] != n
                or receipt["width"] != width or receipt["kind"] != kind or receipt["source"] != i):
            raise ArithmeticError("The native block has no matching production receipt")
        active.append((kind, i, offset, n, width, digest, directory))
    # The classical blocks enter first so the solver can test extension at a fixed first correction.
    active.sort(key=lambda row: (row[0], row[1]))
    return active


def chunks(block):
    kind, source, offset, n, width, expected_digest, directory = block
    header = BytesIO()
    np.lib.format.write_array_header_1_0(header, {"descr":"<u4", "fortran_order":False, "shape":(n,width)})
    digest = sha256(header.getvalue())
    next_row = 0
    for path in sorted(directory.glob("[0-9]*.json.gz")):
        record = json.loads(gzip.decompress(path.read_bytes()))
        meta, rows = record["inputs"], record["rows"]
        if (meta["first"] != next_row or meta["stop"] != next_row + len(rows)
                or meta["kind"] != kind or meta["source"] != source or meta["width"] != width
                or any(d <= 0 or len(a) != width for d, a in rows)):
            raise ArithmeticError("Incomplete or overlapping rational target rows")
        residues = np.asarray([[v%PRIME*pow(d,-1,PRIME)%PRIME for v in a] for d,a in rows], dtype="<u4")
        digest.update(residues.tobytes())
        yield offset + next_row, rows, residues
        next_row += len(rows)
    if next_row != n or digest.hexdigest() != expected_digest:
        raise ArithmeticError("The original full modular coupling failed to replay")


def select(blocks, dimension):
    def inputs():
        for block in blocks:
            for offset, rows, values in chunks(block):
                yield range(offset, offset + len(rows)), rows, values
    return select_batches(inputs(), dimension)


def select_batches(batches, dimension, stop_when_full=False):
    selected, denominators, numerators, columns = [], [], [], []
    reduced = None
    determinant = 1
    for ids, rows, values in batches:
        if len(selected) == dimension:
            if stop_when_full:
                break
            continue
        batch = nmod_mat(values.tolist(), PRIME)
        if columns:
            batch -= nmod_mat(values[:,columns].tolist(), PRIME)*reduced
        es, rank = batch.transpose().rref()
        if not rank:
            continue
        take = directions(es, rank)
        independent = nmod_mat([[batch[i,j] for j in range(batch.ncols())] for i in take], PRIME)
        es, _ = independent.rref()
        extra = directions(es, rank)
        if set(extra) & set(columns):
            raise ArithmeticError("A pivot column was reused")
        small = nmod_mat([[independent[i,j] for j in extra] for i in range(rank)], PRIME)
        basis = small.inv()*independent
        determinant = determinant*int(small.det()) % PRIME
        if columns:
            old = reduced - nmod_mat([[reduced[i,j] for j in extra] for i in range(len(columns))], PRIME)*basis
            reduced = nmod_mat(old.tolist()+basis.tolist(), PRIME)
        else:
            reduced = basis
        columns.extend(extra)
        for i in take:
            d, a = rows[i]
            selected.append(ids[i])
            denominators.append(d)
            numerators.append(a)
        if len(selected) > dimension:
            raise ArithmeticError("Rank exceeds the complete native target dimension")
    return selected, columns, numerators, denominators, determinant


def pack_relations(rows, square, full, pivot_denominators, columns):
    target = fmpz_mat([a for _,a in rows])
    restricted = fmpz_mat([[a[j] for j in columns] for _,a in rows])
    coefficients = square.solve(restricted.transpose()).transpose()
    num, den = coefficients.numer_denom()
    residual = den*target-num*full
    if any(residual.entries()):
        raise ArithmeticError("A row is outside the candidate rational span")
    # The pivot combination equals each input row in the original source normalization.
    result = []
    for i,(d,_) in enumerate(rows):
        integers = [int(num[i,j])*s for j,s in enumerate(pivot_denominators)]
        denominator = int(den)*d
        common = gcd(denominator, *integers)
        result.append([denominator//common, [v//common for v in integers]])
    return result


def atomic(path, content):
    tmp = path.with_suffix(".writing")
    tmp.write_bytes(content)
    tmp.replace(path)


def solve(package, reference, folder, rhs_path, destination, classical_only):
    rhs = json.loads(gzip.decompress(rhs_path.read_bytes()))
    order, target = rhs["order"], rhs["target"]
    ref = json.loads(reference.read_bytes())
    controls = next(t for t in ref["targets"] if (t["equation"],t["target"]) == (order,target))
    blocks = inventory(package,folder,controls,order,target,classical_only)
    selected, columns, integers, denominators, determinant = select(blocks, rhs["dimension"])
    if not selected:
        raise ArithmeticError("The supplied production target has no nonzero pivot")
    full = fmpz_mat(integers)
    square = fmpz_mat([[a[j] for j in columns] for a in integers]).transpose()
    destination.mkdir(parents=True,exist_ok=True)
    signature = sha256(json.dumps([selected,columns,denominators,integers], separators=(",",":")).encode()).hexdigest()
    free_count = 0
    total = 0
    selected_set = set(selected)
    digest = sha256()
    for block in blocks:
        for offset, rows, _ in chunks(block):
            total += len(rows)
            free = [(offset+i,row) for i,row in enumerate(rows) if offset+i not in selected_set]
            if not free:
                continue
            path = destination/f"{offset:06}.json.gz"
            input_digest = sha256(json.dumps(free,separators=(",",":")).encode()).hexdigest()
            if path.exists():
                chunk = json.loads(gzip.decompress(path.read_bytes()))
                if chunk["basis"] != signature or chunk["input"] != input_digest:
                    raise ValueError("Incompatible elimination checkpoint")
            else:
                coefficients = pack_relations([row for _,row in free],square,full,denominators,columns)
                chunk = {"basis":signature,"input":input_digest,
                         "rows":[[i,d,c] for (i,_),(d,c) in zip(free,coefficients,strict=True)]}
                encoded = json.dumps(chunk,separators=(",",":")).encode()
                atomic(path,gzip.compress(encoded,compresslevel=5,mtime=0))
            digest.update(gzip.decompress(path.read_bytes()))
            free_count += len(free)
    rhs_rows = [[rhs["denominator"],rhs["numerators"]]]
    particular = pack_relations(rhs_rows,square,full,denominators,columns)[0]
    if free_count + len(selected) != total:
        raise ArithmeticError("The homogeneous chart is incomplete")
    result = {"order":order,"target":target,"classical_only":classical_only,"target_dimension":rhs["dimension"],
              "evaluation_coordinates":rhs["width"],"incident_source_directions":total,
              "rational_rank":len(selected),"minor_mod_1000033":determinant,"basis_sha256":signature,
              "pivot_variables":selected,"pivot_evaluations":columns,"homogeneous_relations":free_count,
              "exact_homogeneous_zero_coordinates":free_count*rhs["width"],"relations_sha256":digest.hexdigest(),
              "rhs_terms":rhs["source_terms"],"particular_denominator":particular[0],
              "particular_pivot_numerators":particular[1],"exact_particular_zero_coordinates":rhs["width"]}
    atomic(destination/"result.json",(json.dumps(result,indent=2)+"\n").encode())
    print(order,target,total,len(selected),free_count,determinant,flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package",type=Path,required=True)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--folder",type=Path,required=True)
    p.add_argument("--rhs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--classical-only",action="store_true")
    a=p.parse_args()
    solve(a.package.resolve(),a.reference,a.folder,a.rhs,a.out,a.classical_only)
