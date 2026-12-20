"""Compare every previously classified charge and enumerate both derivative quotients."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

MAIN = Path(__file__).resolve().parents[1]
HISTORICAL = MAIN.parent / "su_full_jet_census_20261206" / "data"
NAMES = {
    3: (
        "su3-two-degree14-rotations",
        "e9b76937a86e79aef4ee063b7c5fb970514e3329345dc5377f16707501631339",
        "9b24133bb063f7bfe119a16eaf8c186420f1d574641931cb4f3abfc9ea25f7c6",
    ),
    4: (
        "su4-complete-level24",
        "02b9afbfbf68e095a4b0366ea8c46476601de687de0a9389a6a537979482d8b0",
        "5d835bbd617c053015af2f3cc3acea4f7f2e2f02bbce8e090a522ad28030b002",
    ),
}


def verify(N, record):
    root, prod_hash, descendant_hash = NAMES[N]

    def prior(leaf, expected):
        p = HISTORICAL / f"{root}-{leaf}.json"
        raw = p.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == expected
        print(expected, p.name)
        d = json.loads(raw)
        assert d["colours"] == N
        return d

    products = prior("stable-products", prod_hash)
    descendants = prior("descendants", descendant_hash)
    old = {tuple(q): rest for q, *rest in products["charges"]}
    detail = {tuple(q): rest for q, *rest in descendants["nonzero_fortuitous_charges"]}
    assert len(old) == products["total"]["charges"] == descendants["total"]["charges"]
    assert set(detail) <= old.keys()
    current = defaultdict(Counter)
    levels = defaultdict(Counter)
    with gzip.open(MAIN / "data" / f"su{N}.csv.gz", "rt") as f:
        for row in csv.reader(f):
            if row[0] == "N":
                continue
            (
                n,
                j,
                a,
                b,
                i,
                l,
                k,
                y,
                c,
                sc,
                fc,
                rel,
                incoming,
                outgoing,
                h,
                s,
                p,
                v,
                vs,
                vp,
                excess,
                indec,
                quotient,
            ) = map(int, row)
            q = (a, b, i, l, k)
            assert n == N and j == 2 * sum(q) + a + b
            assert p <= s and excess >= v - vs >= 0 and indec >= v - vp >= 0
            current[q].update(
                classical=h,
                stable_image=s,
                proper_products=p,
                outside_stable=excess,
                translations=v,
                translated_modulo_stable=v - vs,
                translated_modulo_products=v - vp,
                quotient_by_products_and_translations=quotient,
                quotient_by_stable_products_and_translations=excess - v + vs,
                blocks=1,
                nonzero_blocks=int(h > 0),
            )
    assert old.keys() < current.keys()
    for q, z in current.items():
        j = 2 * sum(q) + sum(q[:2])
        h, s, p = (z[k] for k in ["classical", "stable_image", "proper_products"])
        e = z["translated_modulo_stable"]
        if q in old:
            assert old[q] == [
                h,
                s,
                h - s,
                p,
                z["quotient_by_products_and_translations"],
            ], (q, old[q], z)
            assert detail.get(q, [0] * 4) == [h - s, 0, e, h - s - e], (q, z)
        levels[j].update(z)
        levels[j].update(
            charges=1,
            nonzero_charges=int(h > 0),
            historical_positive_charges=int(q in old),
        )
    total = sum(levels.values(), Counter())
    assert total["charges"] == len(current)
    print(
        "matched prior SU",
        N,
        "positive charges",
        len(old),
        "previous excess weights",
        len(detail),
    )
    print("total", dict(sorted(total.items())))
    path = MAIN / "data" / f"su{N}-levels.csv"
    columns = ["j"] + list(levels[0])
    lines = [",".join(columns)] + [
        ",".join(map(str, [j] + [levels[j][k] for k in columns[1:]]))
        for j in range(products["cutoff"] + 1)
    ]
    data = ("\n".join(lines) + "\n").encode()
    if record:
        path.write_bytes(data)
    assert path.read_bytes() == data
    print(hashlib.sha256(data).hexdigest(), path.name)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours", type=int, choices=(3, 4))
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for N in [args.colours] if args.colours else [3, 4]:
        verify(N, args.record)
