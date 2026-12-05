"""Check the characteristic-zero obstruction with Python integer arithmetic and literal native products."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import gcd
from operator import mul
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from incoming_matrix import FAMILIES, HERE, matrix, source
from review_integer_graphs import dot, ordered_columns, point, tensors
from review_integer_traces import original_rules
from verify_native import sign


PRODUCT = HERE.parent / "f4_complete_source_20261124" / "closed_product_rational.json"


def closed_terms():
    terms = json.loads(PRODUCT.read_bytes())["terms"]
    brackets = Counter()
    for term in terms:
        oriented = (*term["marked_pair"], term["marked_bilinear_last"])
        if len(set(oriented)) == 3:
            key = (tuple(term["omitted_flavours"]), tuple(term["scalar_bilinear"]), tuple(sorted(oriented)))
            brackets[key] += sign(oriented) * term["coefficient"]
    if len(terms) != 87 or any(brackets.values()):
        raise ArithmeticError("A classical splitting coefficient survives in the original product")
    return [term for term in terms if term["marked_pair"] == [2, 3]]


def product_values(detector):
    terms = closed_terms()
    native, _, bases = tensors()
    lower, upper, _ = bases[4]
    upper = upper.transpose(0, 2, 1, 3)
    columns = np.array(detector["point_colour_columns"])
    values = np.empty(len(columns), dtype=object)
    for j in np.unique(columns // 52):
        fields, _, _ = point(detector["first_seed"] + int(j))
        forward = tuple(csr_matrix(x) for x in fields)
        backward = tuple(x.T.tocsr() for x in forward)

        def alternate(corner, mats, omit):
            labels = (tuple(i for i in range(4) if i != omit),)
            return (-1)**omit * ordered_columns(corner, [(0, (0, 1, 2))], mats, labels)

        needed = {p for term in terms for p in permutations(term["omitted_flavours"])}
        left = {i: alternate(lower, backward, i) for i in {p[0] for p in needed}}
        right = {k: alternate(upper, forward, k) for k in {p[2] for p in needed}}
        scalars = {}
        for mid, end in sorted({p[1:] for p in needed}):
            acted = alternate(right[end], forward, mid)
            for first in sorted(i for i in left if (i, mid, end) in needed):
                scalars[first, mid, end] = dot(left[first], acted)
        pos = np.flatnonzero(columns // 52 == j)
        evaluated = np.zeros(52, dtype=object)
        for term in terms:
            total = sum(scalars[p] for p in permutations(term["omitted_flavours"]))
            i, k = term["scalar_bilinear"]
            gram = dot(fields[i].T, fields[k])
            mark = fields[term["marked_bilinear_last"]]
            evaluated += (term["coefficient"] * total * gram
                          * (native.reshape(52, 676) @ mark.T.ravel()).astype(object))
        values[pos] = evaluated[columns[pos] % 52]
    return values.tolist()


def verify(folder, replay_product=False):
    cert = json.loads(gzip.decompress((folder / "detector.json.gz").read_bytes()))
    columns = cert["point_colour_columns"]
    weights = [int(s, 16) for s in cert["primitive_integral_weights_hex"]]
    if (len(weights) != len(set(columns)) or len(columns) != 1851 or gcd(*weights) != 1
            or cert["common_denominator"] != 81):
        raise ArithmeticError("The integral weight vector or its evaluation frame changed")
    raw = gzip.decompress((folder / "middle.i64.gz").read_bytes())
    middle = np.frombuffer(raw, dtype="<i8").reshape(1851, len(weights))
    if sha256(raw).hexdigest() != cert["table_sha256"] or int(matrix(middle % 1009).det()) != 756:
        raise ArithmeticError("The sparse middle evaluation minor failed")
    last = int(cert["last_middle_numerator_hex"], 16)
    if not last or [sum(map(mul, row.tolist(), weights)) for row in middle] != [0]*1850 + [last]:
        raise ArithmeticError("The functional does not extract the selected original middle coefficient")
    product = json.loads((folder / "product.json").read_bytes())
    closed_terms()
    if replay_product and product_values(cert) != product["product_coordinates"]:
        raise ArithmeticError("Independent original product reconstruction failed")
    numerator = sum(map(mul, product["product_coordinates"], weights))
    if (numerator != int(product["raw_pairing_hex"], 16) or Fraction(81*numerator, last) != Fraction(243, 2)
            or len(product["product_coordinates"]) != len(weights)):
        raise ArithmeticError("The normalized product pairing failed")
    counts = {}
    for family in FAMILIES:
        payload = source(family, HERE / "data").read_bytes()
        bank = json.loads(gzip.decompress(payload))
        rows = len(bank["recipes"])
        rule = original_rules(bank, family.startswith("third-"))
        entry = {"rows": rows, "source_sha256": sha256(payload).hexdigest()}
        if rule:
            raw = gzip.decompress((folder / (family + ".i64.gz")).read_bytes())
            arr = np.frombuffer(raw, dtype="<i8").reshape(rows, len(weights))
            for k, row in enumerate(arr):
                if sum(map(mul, row.tolist(), weights)):
                    raise ArithmeticError(("Nonzero rational source pairing", family, k))
            entry.update(integer_entries=arr.size, numerator_sha256=sha256(raw).hexdigest())
        else:
            entry["identically_zero_rows"] = rows
        counts[family] = entry
    if sum(v["rows"] for v in counts.values()) != 10007:
        raise ArithmeticError("The predecessor inventory is incomplete")
    return {"middle_frame_sha256": cert["table_sha256"], "integer_middle_minor_mod_1009": 756,
            "original_product_coefficient": str(Fraction(81*numerator, last)), "families": counts,
            "tested_integer_entries": sum(v.get("integer_entries", 0) for v in counts.values()),
            "exact_zero_by_flavour": sum(v.get("identically_zero_rows", 0) for v in counts.values()),
            "annihilated_native_rows": 10007}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE / "data" / "rational")
    ap.add_argument("--replay-product", action="store_true")
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    result = verify(args.data, args.replay_product)
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads((args.data / "pairings.json").read_bytes()):
        raise ArithmeticError("The published rational pairing receipt changed")
    print(result["original_product_coefficient"], result["annihilated_native_rows"],
          result["tested_integer_entries"], flush=True)
