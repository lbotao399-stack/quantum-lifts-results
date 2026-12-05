"""Pair every native rational boundary and the original product with the integral functional."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from incoming_matrix import HERE, FAMILIES, source
from integer_frame import COMMON_DENOMINATOR, FIRST, first_fields
from integer_images import families
from middle_product import at_fields, coefficients
from rational_image import resolved_terms


def detector(path):
    data = json.loads(gzip.decompress(path.read_bytes()))
    cols = np.array(data["point_colour_columns"])
    vector = [int(s, 16) for s in data["primitive_integral_weights_hex"]]
    if (data["first_seed"] != FIRST or len(cols) != 1851 or len(set(cols)) != 1851
            or len(vector) != 1851 or data["common_denominator"] != COMMON_DENOMINATOR):
        raise ArithmeticError("The rational functional does not refer to the 1851 native probes")
    return data, cols, vector


def gather(folder, family, columns, component=0):
    source_bytes = source(family, HERE/"data").read_bytes()
    expected = {"source_sha256": sha256(source_bytes).hexdigest(),
                "rule": ("original coefficient at Y23", "second pure middle component")[component],
                "first_seed": FIRST, "support": 8, "denominator": COMMON_DENOMINATOR}
    if json.loads((folder / "inputs.json").read_bytes()) != expected:
        raise ArithmeticError("The integral archive has a different source, evaluation, or component")
    data = json.loads(gzip.decompress(source_bytes))
    n = len(data["recipes"])
    out = np.empty((n, len(columns)), dtype=np.int64)
    by_seed = {int(j): np.flatnonzero(columns//52 == j) for j in np.unique(columns//52)}
    seen = set()
    for g, (key, ids) in enumerate(families(data, family.startswith("third-"))):
        step = 32 if key[0]=="traces" else len(ids)
        for part, at in enumerate(range(0, len(ids), step)):
            selected = ids[at:at + step]
            if seen.intersection(selected):
                raise ArithmeticError("Duplicate rational predecessor row")
            for j, pos in by_seed.items():
                path = folder / f"{g:04}-{part:03}-{FIRST+j}.npz"
                with np.load(path, allow_pickle=False) as f:
                    if (f["rows"].tolist() != selected or f["values"].shape != (len(selected), 52)
                            or f["values"].dtype != np.dtype("int64")):
                        raise ArithmeticError("Mismatched integral boundary checkpoint")
                    out[np.ix_(selected, pos)] = f["values"][:, columns[pos] % 52]
            seen.update(selected)
    if len(seen) != n:
        raise ArithmeticError("Incomplete native predecessor family")
    return out


def test_family(name, archive, coeff, n):
    raw = gzip.decompress(archive.read_bytes())
    if len(raw) != 8 * n * len(coeff):
        raise ArithmeticError("Wrong number of original integer boundary entries")
    values = np.frombuffer(raw, dtype="<i8").reshape(n, len(coeff))
    weights = fmpz_mat(len(coeff), 1, coeff)
    for i in range(0, n, 64):
        residual = fmpz_mat(values[i:i+64].tolist()) * weights
        for j, v in enumerate(residual.entries()):
            if v:
                raise ArithmeticError(("Nonzero exact pairing with source row", name, i+j, hex(int(v))))
    return {"source_rows": n, "exact_zero_pairings": n, "integer_entries": values.size,
            "maximum_numerator": max(abs(int(values.min())), abs(int(values.max()))),
            "numerator_sha256": sha256(raw).hexdigest()}


def product_test(columns, weights, last):
    rules = (coefficients()[0],)
    exact = np.empty(len(columns), dtype=object)
    for j in np.unique(columns//52):
        pos = np.flatnonzero(columns//52 == j)
        fields = first_fields(FIRST+int(j))
        values = at_fields(fields, rules, True)[0]
        residues = at_fields(fields, rules, False)[0]
        if [int(x) % 1009 for x in values] != [int(x) % 1009 for x in residues]:
            raise ArithmeticError("The two native product constructions disagree")
        exact[pos] = [values[i] for i in columns[pos] % 52]
    pairing = sum(int(v) * w for v,w in zip(exact,weights))
    if not pairing:
        raise ArithmeticError("The proposed rational functional also kills the closed product")
    coefficient = Fraction(COMMON_DENOMINATOR * pairing, last)
    residue = coefficient.numerator * pow(coefficient.denominator, -1, 1009) % 1009
    if residue != 626:
        raise ArithmeticError("The exact native middle coefficient disagrees with the original frame")
    return {"original_product_coefficient": str(coefficient), "residue_mod_1009": residue,
            "raw_pairing_hex": hex(pairing), "product_coordinates": list(map(int, exact))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("task", choices=("assemble", "test", "product"))
    ap.add_argument("--detector", type=Path, required=True)
    ap.add_argument("--family", choices=FAMILIES)
    ap.add_argument("--checkpoint", type=Path)
    ap.add_argument("--archive", type=Path)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    data, columns, weights = detector(args.detector)
    if args.task == "product":
        result = product_test(columns, weights, int(data["last_middle_numerator_hex"], 16))
        print("Exact original product coefficient", result["original_product_coefficient"])
    else:
        if not args.family:
            ap.error("A source family is required")
        n = len(json.loads(gzip.decompress(source(args.family, HERE/"data").read_bytes()))["recipes"])
        if args.task == "assemble":
            if not args.archive or not args.checkpoint:
                ap.error("The checkpoint directory and output archive are required")
            if not resolved_terms(args.family)[0]:
                ap.error("This family vanishes identically by its original flavour coupling")
            vals = gather(args.checkpoint, args.family, columns)
            raw = vals.astype("<i8", copy=False).tobytes()
            args.archive.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
            print(args.family, vals.shape, sha256(raw).hexdigest(), flush=True)
            result = None
        elif resolved_terms(args.family)[0]:
            if not args.archive:
                ap.error("The exact integral numerator archive is required")
            result = test_family(args.family, args.archive, weights, n)
        else:
            result = {"source_rows": n, "zero_by_flavour": n}
        if args.task == "test":
            print(args.family, result, flush=True)
    if args.write and result is not None:
        args.write.write_text(json.dumps(result, separators=(",", ":"))+"\n")
