"""Evaluate proper products modulo a certified boundary in uncompressed ordinary-weight frames."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from compressed_images import setup
from modular_minors import determinant, minor
from product_quotient import expand_recipe, literal_rows, recipes_at
from two_flavours import PRIME, native


def calculate(repository, libraries, packet, checks, spin):
    setup(repository)
    from fortuity.bmn.words import content
    from sp_graviton_singlets import product_values

    group, weight, level = packet["group"], tuple(packet["weight"]), packet["level"]
    if (2*sum(weight) != level or packet["prime"] != PRIME or checks["group"] != group
            or tuple(checks["weight"]) != weight or packet["dimensions"] != checks["dimensions"]
            or packet["cohomology_upper"] != checks["cohomology_upper"]
            or packet["proper_lower"] != checks["proper_lower"]):
        raise ValueError("The ordinary-weight packet and independent check disagree")
    image = packet["images"][spin]
    if image["spin"] != spin+1:
        raise ValueError("The stored incoming arrow has the wrong spin")
    ranks = checks["boundary_ranks"]+[0]
    incoming = ranks[spin+1]
    upper = packet["dimensions"][spin+1]-ranks[spin+2]-checks["proper_lower"][spin+1]
    if incoming != upper:
        raise ValueError("The full incoming image is not determined")
    sources = [tuple(tuple(t) for t in multi) for multi in image["witnesses"]]
    if len(sources) != incoming:
        raise ValueError("The incoming basis size differs")
    degrees = [sum(content(word)[3:6]) for word in sources]
    family, recipes = recipes_at(group, weight, spin)
    frames, images, all_products = [], [], []
    for spec in image["frames"]:
        d = spec["degree"]
        frame, variation = native(repository, libraries, group, d, spec["points"], spec["k"], image["seed"]+71*d)
        frames.append((d, frame))
        selected = [i for i, n in enumerate(degrees) if abs(n-d) == 1]
        boundary = np.zeros((incoming, frame.ncols), dtype=np.int64)
        for start in range(0, len(selected), 64):
            indices = selected[start:start+64]
            boundary[indices] = variation([sources[i] for i in indices])
        images.append(boundary)
        all_products.append(product_values(family, recipes, frame, d))
    boundaries = np.concatenate(images, axis=1)
    if sha256(boundaries.astype("<u4").tobytes()).hexdigest() != image["full_evaluation_sha256"]:
        raise ArithmeticError("The independent incoming evaluation differs")
    values = np.concatenate(all_products, axis=1)
    selected, cols, det = minor(np.vstack((boundaries, values)), PRIME)
    if selected[:incoming] != list(range(incoming)):
        raise ArithmeticError("Lost an incoming basis vector")
    chosen = [i-incoming for i in selected[incoming:]]
    literal = [expand_recipe(family, recipes[i]) for i in chosen]
    rebuilt = np.concatenate([literal_rows(frame, group, libraries, d, literal) for d, frame in frames], axis=1)
    if not np.array_equal(rebuilt, values[chosen]):
        raise ArithmeticError("Literal product expansions differ")
    if determinant(np.vstack((boundaries[:,cols], rebuilt[:,cols])), PRIME) != det:
        raise ArithmeticError("The independently evaluated joint determinant differs")
    common = dict(group=group, weight=list(weight), spin=spin, prime=PRIME, incoming_rank=incoming,
                  product_rank_lower=len(chosen), combined_rank=len(selected), determinant=det)
    if len(chosen) > checks["cohomology_upper"][spin]:
        raise ArithmeticError("Product rank exceeds the rational upper bound")
    native_packet = dict(**common, level=level, columns=cols, recipes=[recipes[i] for i in chosen],
                         witnesses=[[family[j]["name"] for j in recipes[i]] for i in chosen])
    independent = dict(**common, level=level, literal_product_coordinates=rebuilt.size,
                       rational_upper=checks["cohomology_upper"][spin],
                       saturated=len(chosen)==checks["cohomology_upper"][spin])
    return native_packet, independent


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("repository", "libraries", "column", "review", "out", "product-review"):
        p.add_argument("--"+k, required=True, type=Path)
    p.add_argument("--spin", required=True, type=int)
    a = p.parse_args()
    column = json.loads(a.column.read_bytes())
    checked, = [r for r in json.loads(a.review.read_bytes())
                if r["group"] == column["group"] and r["weight"] == column["weight"]]
    result, review = calculate(a.repository.resolve(), a.libraries.resolve(), column, checked, a.spin)
    for path, data in ((a.out, result), (a.product_review, review)):
        path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    print(review)
