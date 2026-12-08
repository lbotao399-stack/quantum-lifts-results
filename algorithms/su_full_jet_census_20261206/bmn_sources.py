"""Reconstruct the ordinary derivative-free sources from the pinned Fortuity highest-weight census."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha1, sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from frontier import CUTOFFS

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bmn_level_census_20261205"))
from flavour_spectrum import flavour_weights
from review_three import weight_multiplicity

flavour_character = cache(flavour_weights)


SOURCE_BLOBS = {3: "b6ffb2269078652ac417d21e0f3d02c25784cfc4",
                4: "d884711aae4fe1e640a563d212fad39eddbc7cb5"}
THRESHOLD_SHA256 = "4283443b85d633a22bf9fa03c8bf1444715140dc59a65d38892ee2fbf1a2d07d"


def native_dimensions(data, n):
    dims = defaultdict(dict)
    with gzip.open(data / f"su{n}-cochains.csv.gz", "rt") as f:
        for record in csv.DictReader(f):
            if int(record["n_plus"]) or int(record["n_minus"]):
                continue
            w = tuple(int(record[f"theta_{i}"]) for i in (1, 2, 3))
            if int(record["N"]) != n or int(record["j"]) != 2 * sum(w):
                raise ValueError("Incorrect derivative-free native charge")
            key = int(record["Y"]), int(record["C"])
            if key in dims[w]:
                raise ValueError("Duplicate parity row")
            dims[w][key] = int(record["finite"])
    expected = {(i, j, q-i-j) for q in range(CUTOFFS[n]//2 + 1)
                for i in range(q+1) for j in range(q-i+1)}
    if set(dims) != expected:
        raise ValueError("Incomplete derivative-free inventory")
    return dims


def native_factors(repository, n):
    vendor = repository / "algorithms/bmn_rank_certificates_20261117/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor"
    if sha256((vendor/"fortuity/bmn/words.py").read_bytes()).hexdigest() != "f74fba895060d3d5fb88922fff4ff38ff8d03546a8d56e7b25700fa19e93fe3e":
        raise ValueError("The native BMN letter and graviton conventions differ")
    sys.path.insert(0, str(vendor))
    from fortuity.bmn.words import Q_expr, expr_sector, graviton_generators

    factors = Counter()
    for name, expr in graviton_generators(n, 1):
        spin, *w = expr_sector(expr)
        if Q_expr(expr) or {sum(map(len, word)) for word in expr} != {sum(w)-spin}:
            raise ArithmeticError("A single-graviton component fails classical closure or grading")
        if name[0] not in ("u", "v", "w") or not 2 <= name[1] <= n or sum(w) > n+2:
            raise ValueError("Unexpected single-graviton component")
        factors[tuple(w), sum(w)-spin] += 1
    return factors


def check_lower_levels(data, n, factors, ordinary):
    paths = [data / f"su{n}-{stem}.zip" for stem in ("through16", "quantum-through16")]
    hashes = [sha256(p.read_bytes()).hexdigest() for p in paths]
    receipt, = (v for v in json.loads((data / "quantum-through16-review.json").read_bytes())
                if v["colours"] == n)
    if (hashes != [receipt["classical_sha256"], receipt["sha256"]]
            or receipt["through"] != 16 or receipt["classical"] != receipt["permanent"]
            or any(receipt["induced_rank_sums"])):
        raise ValueError("The lower-level all-order basis has changed")
    factor_blocks = set(factors)
    with ZipFile(paths[0]) as classical, ZipFile(paths[1]) as quantum:
        for w, rows in ordinary.items():
            if 2*sum(w) > 16:
                continue
            key = "0-0-" + "-".join(map(str, w)) + ".json"
            base = json.loads(classical.read(f"su{n}/"+key))
            lifted = json.loads(quantum.read(key))
            if base["weight"] != [0, 0, *w] or base["weight"] != lifted["charges"][0]:
                raise ValueError("The native lower-level charge differs")
            classes = {v["length"]: sum(s["cohomology"] for s in v["sectors"]) for v in base["rows"]}
            lifts = {v["length"]: v["classes"] for v in lifted["lifts"] if v["grade"] == 0
                     and len(v["corrections"]) == min(w)}
            for spin, row in enumerate(rows):
                length = sum(w)-spin
                if classes.get(length, 0) != row["cohomology"] or lifts.get(length, 0) != row["cohomology"]:
                    raise ArithmeticError("The published source multiplicity differs from the native lifted basis")
                factor_blocks.discard((w, length))
    if factor_blocks:
        raise ValueError("A single-graviton block is outside the previously lifted native basis")
    return dict(classical_sha256=hashes[0], quantum_sha256=hashes[1],
                single_graviton_components=factors.total(), distinct_factor_blocks=len(factors))


def highest_columns(source, n):
    raw = source.read_bytes()
    if sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest() != SOURCE_BLOBS[n]:
        raise ValueError("The Fortuity input differs from the pinned Git blob")
    table = json.loads(raw)
    if table["N"] != n:
        raise ValueError("Wrong colour rank")
    columns = {}
    defects = []
    for c in table["columns"]:
        w = tuple(c["lam"])
        if (w != tuple(sorted(w, reverse=True)) or w in columns or 2*sum(w) != c["j"]
                or c["rep"] != [w[0]-w[1], w[1]-w[2]] or not c["all_checks"]):
            raise ValueError("Invalid highest-weight column")
        records = []
        outgoing = 0
        index = 0
        for spin, b in enumerate(c["sectors"]):
            m, h, g = b["m"], b["h"], b["grav"]
            incoming = m-h-outgoing
            if (b["twoJ"] != spin or 2*b["E"] != c["j"]-spin or not b["check"]
                    or min(incoming, h, g, h-g) < 0 or h-g != b["BH"]):
                raise ArithmeticError("Inconsistent unsigned highest-weight ranks")
            # The upstream graviton rank is rank(boundaries, products) minus rank(boundaries).
            records.append((m, outgoing, incoming, incoming+g, h, g))
            if h != g:
                defects.append((w, spin, h-g))
            index += (-1)**spin*h
            outgoing = incoming
        if outgoing or index != c["index"] or index != c["euler"]:
            raise ArithmeticError("The top boundary or exact column index disagrees")
        columns[w] = records
    expected = {(i,j,q-i-j) for q in range(2, CUTOFFS[n]//2+1)
                for i in range(q+1) for j in range(i+1) if 0 <= q-i-j <= j}
    if set(columns) != expected or defects != ([((7, 4, 4), 5, 1)] if n == 3 else []):
        raise ValueError("Incomplete highest-weight inventory or an additional non-graviton")
    return columns


def level20_cartan(data, n, ordinary):
    path = data / f"su{n}-level20-span.zip"
    review = json.loads((data/f"su{n}-level20-span-review.json").read_bytes())
    if review["archive_sha256"] != sha256(path.read_bytes()).hexdigest() or (review["colours"], review["level"]) != (n, 20):
        raise ValueError("The independent level-20 product replay differs")
    known = {}
    seen = set()
    with ZipFile(path) as z:
        manifest = json.loads(z.read("level.json"))
        for family in manifest["representatives"]:
            record = json.loads(z.read(family["member"]))
            if record["weight"][:2] != [0, 0]:
                continue
            ranks = Counter()
            for s in record["nonzero_sectors"]:
                if (not 0 < s["determinant"] < manifest["prime"] or s["translations"]
                        or s["products"] != s["dimension"] or s["parity"] != (-1)**s["length"]):
                    raise ValueError("A derivative-free product determinant differs")
                ranks[s["length"]] += s["dimension"]
            for full in family["orbit"]:
                w = tuple(full[2:])
                if full[:2] != [0,0] or w in seen or sum(w) != 10:
                    raise ValueError("Incorrect derivative-free orbit")
                seen.add(w)
                upper = {s["length"]:s["cohomology"] for s in ordinary[w]}
                if any(value > upper[y] for y,value in ranks.items()):
                    raise ArithmeticError("The Cartan lower bound exceeds the highest-weight census")
                if all(ranks[y] == h for y,h in upper.items()):
                    known[w] = sum(upper.values())
    if seen != {w for w in ordinary if sum(w)==10}:
        raise ValueError("The level-20 product comparison omits a derivative-free charge")
    return dict(archive_sha256=review["archive_sha256"], injective=[[w,h] for w,h in sorted(known.items())])


def calculate(repository, data, source, threshold, n):
    dims = native_dimensions(data, n)
    columns = highest_columns(source, n)
    if n == 3 and sha256(threshold.read_bytes()).hexdigest() != THRESHOLD_SHA256:
        raise ValueError("The independent all-order R-007 certificate differs")
    ordinary = {}
    levels = defaultdict(Counter)
    arrows = []
    for w, by_length in sorted(dims.items(), key=lambda pair: (sum(pair[0]), pair[0])):
        q = sum(w)
        if set(by_length) != {(y, c) for y in range(q+1) for c in (-1, 1)}:
            raise ValueError("Incomplete native length or parity")
        weights = {}
        for highest in columns:
            if sum(highest) != q:
                continue
            mult = weight_multiplicity(highest, w)
            if flavour_character(highest)[w] != mult:
                raise ArithmeticError("The Weyl and interlacing multiplicities differ")
            if mult:
                weights[highest] = mult
        rows = []
        for spin in range(q+1):
            m, out, inc, joint, h, grav = (sum(k*columns[v][spin][i] for v,k in weights.items()
                                               if spin < len(columns[v])) for i in range(6))
            if q == 0:
                m = h = joint = grav = 1  # The native unit is the empty product.
            y = q-spin
            if m != by_length[y, -1]+by_length[y, 1] or m-out-inc != h:
                raise ArithmeticError(("Ordinary cochain character differs", n, w, y))
            remainder = weight_multiplicity((7,4,4), w) if (n, q, spin) == (3, 15, 5) else 0
            if m-out-joint != remainder or h-grav != remainder:
                raise ArithmeticError("The boundaries and known closed sources do not exhaust the cochains")
            row = dict(length=y, cochains=m, outgoing=out, incoming=inc,
                       boundaries_and_gravitons=joint, cohomology=h, gravitons=grav, threshold=remainder)
            rows.append(row)
            levels[2*q].update(cochains=m, classical=h, gravitons=grav, threshold=remainder)
        ordinary[w] = rows
        levels[2*q]["ordinary_charges"] += 1
        if 2*q == 28 and min(w) >= 4:
            arrows.append(dict(source=(0,0,*w), target=(4,4,*(a-4 for a in w)),
                               highest_weight_multiplicities=[(v,k) for v,k in sorted(weights.items())],
                               rows=[row for row in rows if row["cochains"]]))
    if len(arrows) != 6:
        raise ArithmeticError("Incorrect level-28 fourth-order source inventory")
    lower = check_lower_levels(data, n, native_factors(repository, n), ordinary)
    return dict(colours=n, cutoff=CUTOFFS[n], upstream_git_blob=SOURCE_BLOBS[n],
                native_character_sha256=sha256((data/f"su{n}-cochains.csv.gz").read_bytes()).hexdigest(),
                threshold_sha256=THRESHOLD_SHA256 if n == 3 else None, lower_basis=lower,
                degree10_cartan=level20_cartan(data,n,ordinary),
                highest_weight_columns=len(columns), by_level=dict(sorted(levels.items())), level28_fourth=arrows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--colours", type=int, choices=(3, 4), required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--threshold", type=Path, default=Path(__file__).resolve().parents[1]
                        / "su3_coupled_rank_20261205/data/all-orders.json")
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.source, args.threshold, args.colours)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The reconstructed derivative-free census differs")
    print(result["colours"], result["highest_weight_columns"], result["by_level"][28], flush=True)
