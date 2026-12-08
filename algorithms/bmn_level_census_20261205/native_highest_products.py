"""Integral proper products modulo a complete native highest-weight boundary."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from bordered_minor import product
from cartan_kernel import coefficient_rows, restriction
from compressed_images import setup
from highest_product_minor import highest_kernel, integral_rows
from modular_minors import determinant
from panel_minor import panel_minor
from prime251_elimination import factor
from product_quotient import expand_recipe, product_rows, recipes_at
from shared_trace_evaluation import evaluate
from singlet_images import expand_sources
from spin_six import checked_rows


def boundary_frame(data, group, weight, classes, libraries):
    with ZipFile(data/f"{group}.zip") as z:
        chars = json.loads(z.read("characters.json"))
    flavour, = (r for r in json.loads((data/"spin-seven-flavours.json").read_bytes()) if r["group"] == group)
    seven = {tuple(c["weight"]): c["highest"] for c in flavour["columns"]}
    with ZipFile(data/"spin-six.zip") as z:
        receipt = checked_rows(z, group, chars, seven)[weight]
        path = group+"/"+ "-".join(map(str, weight))+"/boundary.json"
        packet = json.loads(z.read(path))
    tensor_weight = weight if packet.get("construction") == "highest_tensor_product" else None
    rows = expand_sources(packet["witnesses"], 6, tensor_weight)
    values, _, _ = evaluate(group, 251, packet["width"], rows, packet["probes"], classes, libraries, True)
    if (sha256(values.astype("<u2", copy=False).tobytes()).hexdigest() != packet["evaluation_sha256"]
            or determinant(values[:, packet["evaluation_columns"]], 251) != receipt["determinant"]):
        raise ArithmeticError("The literal spin-six boundary frame differs")
    return packet, values


def literal_cycles(family, allowed, witnesses, weight, spin):
    from fortuity.bmn.words import Q_expr, charges_of_content, content
    from hw_extremal import action
    from protected import graph_expr

    @lru_cache(maxsize=2048)
    def expanded(recipe):
        return expand_recipe(family, recipe)

    rows, retained = [], []
    for terms in witnesses:
        row = Counter()
        for c, raw in terms:
            recipe = tuple(raw)
            if not isinstance(c, int) or c == 0 or recipe not in allowed:
                raise ValueError("Invalid proper-product coefficient or recipe")
            for word, value in expanded(recipe).items():
                row[word] += c * value
        row = {w: c for w, c in row.items() if c}
        if not row:
            continue
        full = {((), w): c for w, c in row.items()}
        if (any(charges_of_content(content(w)) != (spin, *weight) for w in row)
                or any(action(full, i, i+1) for i in (0, 1)) or graph_expr(Q_expr(row))):
            raise ArithmeticError("An integral highest-weight product fails its native equations")
        rows.append((len(rows), None, row))
        retained.append(terms)
    return rows, retained


def calculate(repository, libraries, data, group, weight, saved=None):
    classes = setup(repository)
    packet, boundary = boundary_frame(data, group, weight, classes, libraries)
    return products_on_frame(group, weight, 5, packet, boundary, classes, libraries, saved)


def products_on_frame(group, weight, spin, packet, boundary, classes, libraries, saved=None):
    if (packet["group"] != group or tuple(packet["highest_weight"]) != weight or packet["spin"] != spin+1
            or packet["prime"] != 251 or boundary.shape != (packet["rank_lower"], packet["width"])):
        raise ValueError("The boundary and the product sector differ")
    if saved is None:
        family, recipes, kernel = highest_kernel(group, weight, spin)
        candidates = integral_rows(kernel, recipes, range(kernel.shape[0]))
    else:
        family, recipes = recipes_at(group, weight, spin)
        candidates = saved["witnesses"]
    rows, witnesses = literal_cycles(family, set(map(tuple, recipes)), candidates, weight, spin)
    products, _, _ = evaluate(group, 251, packet["width"], rows, packet["probes"], classes, libraries, True)
    base = packet["evaluation_columns"]
    if saved is None:
        used = set(base)
        rest = [j for j in range(packet["width"]) if j not in used]
        boundary_det, coefficients = factor(boundary, products[:, base].T, columns=base, transpose=True)
        if not boundary_det or boundary_det != packet["determinant"]:
            raise ArithmeticError("The solved boundary block has the wrong determinant")
        residual = product(coefficients.T, boundary[:, rest], 251, products[:, rest])
        selected, extra, product_det = panel_minor(residual, 251)
        columns = [rest[i] for i in extra]
        witnesses = [witnesses[i] for i in selected]
        rows = [rows[i] for i in selected]
        products = products[selected]
    else:
        columns = saved["extra_columns"]
    count = len(witnesses)
    if (len(columns) != count or len(set(base+columns)) != len(base)+count
            or any(j < 0 or j >= packet["width"] for j in columns)):
        raise ValueError("Invalid columns for the extended native image")
    if saved is not None:
        # Recover the same Schur complement from a right solve on the selected columns.
        boundary_det, coefficients = factor(boundary, boundary[:, columns], columns=base)
        if not boundary_det or boundary_det != packet["determinant"]:
            raise ArithmeticError("The independent boundary determinant differs")
        residual = product(products[:, base], coefficients, 251, products[:, columns])
        product_det = determinant(residual, 251)
    det = boundary_det * product_det % 251
    if not det:
        raise ArithmeticError("The product classes are dependent modulo the full boundary")
    # Evaluate the factors individually before graded multiplication on the same fields.
    basis = sorted({tuple(raw) for terms in witnesses for c, raw in terms})
    values = product_rows(group, libraries, classes, dict(packet, layout="cyclic"), family, basis, False)
    by_recipe = {r: v.astype(np.int64) for r, v in zip(basis, values)}
    for terms, literal in zip(witnesses, products):
        total = sum((c % 251)*by_recipe[tuple(r)] for c, r in terms)
        if not np.array_equal(total % 251, literal):
            raise ArithmeticError("Multiplication of individual factors differs from the literal cycle")
    cartan = list(coefficient_rows(group, [{"expr": {((),w): c for w,c in row.items()}}
                                         for _, _, row in rows], [(i,) for i in range(count)]))
    result = dict(group=group, weight=list(weight), spin=spin, prime=251, incoming_rank=len(boundary),
                  product_rank=count, boundary_determinant=packet["determinant"], determinant=det,
                  extra_columns=columns, witnesses=witnesses, literal_trace_words=[len(r) for _, _, r in rows],
                  product_sha256=sha256(products.astype("<u2", copy=False).tobytes()).hexdigest(),
                  cartan=restriction(group, weight, spin, cartan, 251, det) if count else None)
    # The public packet also serves in-memory callers, before any JSON round trip.
    result = json.loads(json.dumps(result))
    if saved is not None and result != json.loads(json.dumps(saved)):
        raise ArithmeticError("The reconstructed product and restriction certificate differs")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "libraries"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--group", choices=("G2", "Sp3"), required=True)
    p.add_argument("--weight", nargs=3, type=int, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", type=Path)
    mode.add_argument("--out", type=Path)
    a = p.parse_args()
    saved = json.loads(a.verify.read_bytes()) if a.verify else None
    result = calculate(a.repository.resolve(), a.libraries.resolve(), a.data, a.group, tuple(a.weight), saved)
    if a.out:
        a.out.write_text(json.dumps(result, separators=(",", ":"))+"\n")
    print(result["product_rank"], result["determinant"])
