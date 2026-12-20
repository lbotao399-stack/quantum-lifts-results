"""Check the frozen public inputs, their matrix and the starting diagrams."""

import gzip
import hashlib
import json
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def pinned(name, digest):
    v = (ROOT.parent / name).read_bytes()
    assert hashlib.sha256(v).hexdigest() == digest
    return json.loads(v)


def main():
    original = pinned(
        "pro_discovery_20261211/registry-review.json",
        "9f29652193fd410b6777289ecc7fe019ef69fb155ce84f2b64339af5491e7307",
    )
    added = pinned(
        "orthogonal_first_relation_20261212/inventory.json",
        "cc3226e504eab9d91815ed36f59bed17980bfcd59a0f45fb5e72e8896a0cc084",
    )
    claims = {x["id"]: x for x in original["all_claim_metadata"]}
    assert original["baseline_manifest_sha256"] == added["manifest"]
    assert not added["missing"] and len(claims) == 247 and len(added["evidence"]) == 191
    assert set(claims) == set(added["claims"])
    assert set(added["evidence"]) - set(original["all_evidence_titles"]) == {
        "so19_complete_ordered_relation_image_20261211",
        "su7_degree18_interrupted_discovery_20261211",
    }
    print("public claims", len(claims), "evidence", len(added["evidence"]))
    rule = next(
        v["proposition"]["value"]
        for k, v in claims.items()
        if k.endswith("orthogonal-glueballs-scalar-multipliers-readme-md")
    )
    # first.json, so11_quadratic. Git 4b6590be4485232cae8ced807714595186894faf.
    rows = [[40, -200, -880], [-40, 80, 640], [0, 0, 30]]
    det = 0
    for i, j, k in permutations(range(3)):
        parity = int(i > j) + int(j > k) + int(i > k)
        det += (-1) ** parity * rows[0][i] * rows[1][j] * rows[2][k]
    assert int(rule["SO11_three_coordinate_first_det"]) == det == -144000
    print("first det", det)

    def label(t):
        return "".join(chr(64 + v) for v in t)

    data = json.loads(gzip.decompress((ROOT / "data/so11.json.gz").read_bytes()))
    table = {label(r["t"]): r for r in data}
    threshold = claims["historical-class-so11-threshold"]
    assert threshold["charges"]["native_weight"] == [7, 3, 3, 0, 0]
    h = threshold["proposition"]["value"]
    first = table["GCC"]
    assert first["H"][12] == h["cohomology"] == 23
    assert first["roots"][12] == h["fortuitous_dimension"] == 1
    old = claims["public-fortuity-so11-scalar-relation-quotient"]["proposition"]["value"]
    c = old["cochain_dimensions"]
    r = table["EEE"]
    for key, kind in (("cover", "stable"), ("finite", "finite")):
        assert r[key][14:] == [c[kind + "_predecessor"], c[kind + "_terminal"]]
    assert r["relations"][14:] == [21, 17] and r["ideal_out"][14] == 16
    assert r["H"][14] == r["products"][14] == 1 + r["stable_image"][14]
    print("threshold", h, "singlet", c)
    roots = sorted(
        (y, sum(row["t"]), name)
        for name, row in table.items()
        for y, m in enumerate(row["roots"])
        for _ in range(m)
    )
    assert len(roots) == 15
    assert {n for y, d, n in roots if d == y + 1} == {
        "GCC", "EEC", "ECCB", "ECCBB", "CCCBBB"
    }
    print("starting copies by length and degree", roots)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
