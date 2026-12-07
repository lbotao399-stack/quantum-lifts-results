"""Recover the component indices by positive-character subtraction on the finite cochains."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

from schur_characters import branching, partitions, transpose


@cache
def weights(highest):
    a, b, i, j, k = highest
    result = Counter()
    for x in range(j, i+1):
        for z in range(k, j+1):
            for t in range(z, x+1):
                for s in range(b, a+1):
                    result[s, a+b-s, t, x+z-t, i+j+k-x-z] += 1
    if result[highest] != 1 or sum(result.values()) != (a-b+1)*(i-j+1)*(j-k+1)*(i-k+2)//2:
        raise ArithmeticError("The interlacing character has the wrong highest weight or dimension")
    return result


def highest_columns(ordinary):
    remaining = {w: row.copy() for w,row in ordinary.items()}
    highest = {}
    for w in sorted(remaining, reverse=True):
        row = remaining[w]
        if w[0] < w[1] or w[2] < w[3] or w[3] < w[4]:
            continue
        if min(row.values(), default=0) < 0:
            raise ArithmeticError(("Negative highest-weight multiplicity", w))
        highest[w] = +row
        for u, m in weights(w).items():
            for key, value in highest[w].items():
                remaining[u][key] -= m*value
    if any(any(row.values()) for row in remaining.values()):
        raise ArithmeticError("The positive characters leave an ordinary-weight residual")
    return highest


def native_cochains(path, n, cutoff):
    ordinary = defaultdict(Counter)
    with gzip.open(path, "rt") as file:
        for row in csv.DictReader(file):
            w = tuple(int(row[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            y, p = int(row["Y"]), int(row["C"])
            if (int(row["N"]) != n or int(row["j"]) != 2*sum(w)+sum(w[:2])
                    or int(row["j"]) > cutoff or (y,p) in ordinary[w]):
                raise ValueError("The native ordinary cochain inventory differs")
            ordinary[w][y,p] = int(row["finite"])
    for w, row in ordinary.items():
        if set(row) != {(y,p) for y in range(sum(w)+1) for p in (-1,1)}:
            raise ValueError("Missing native length or charge-conjugation parity")
    return ordinary


def permanent_characters(n, cutoff, get, cochains, one_dot_products=False):
    full, partial = {}, {}
    for suffix, rows, hfield in (("taylor-hooks", "hooks", 5), ("full-window-hooks", "new_diagrams", 2)):
        for record in get(f"su{n}-{suffix}.json")[rows]:
            width = record["first_row"]
            shape = (width,) + (1,)*(record["degree"]-width)
            if shape in full:
                raise ValueError("A protected hook occurs twice")
            signed = Counter()
            for sector in record["sectors"]:
                if sector[hfield] and sector[1] != (-1)**sector[0]:
                    raise ArithmeticError("The protected hook has a different parity")
                signed[sector[1]] += sector[hfield]
            full[shape] = signed
    first = 12 if n == 3 else 11
    kernel = get(f"su{n}-degree12-restriction.json")["kernel"]
    for q in range(first, cutoff//2+1):
        for shape in partitions(q):
            if shape[0] > 3:
                continue
            theta = transpose(shape)
            row = cochains[(0,0)+theta+(0,)*(3-len(theta))]
            signed = Counter()
            for (y,p), h in row.items():
                signed[p] += p*(-1)**y*h
            if min(signed.values(), default=0) < 0:
                raise ArithmeticError("Negative signed derivative-free multiplicity")
            missing = [v for v in kernel if tuple(v["diagram"]) == shape]
            if missing:
                for v in missing:
                    signed[(-1)**v["length"]] -= v["copies"]
                if min(signed.values()) < 0:
                    raise ArithmeticError("The Cartan kernel exceeds the closed classes")
                partial[shape] = signed
            else:
                full[shape] = signed
    if n == 3:
        for row in get("su3-one-dot-product-diagrams.json")["wide_proper_product_lower"]:
            h = row["lengths"]
            full[tuple(row["diagram"])] = Counter({-1: sum(h[1::2]), 1: sum(h[::2])})
    else:
        for row in get("su4-level23-four-rotations.json")["additional_diagrams"]:
            if row["cartan_injective"]:
                full[tuple(row["diagram"])] = Counter({-1: row["negative"], 1: row["positive"]})
        if one_dot_products:
            products = get("su4-level23-one-dot.json")
            detected = branching(tuple(products["balanced_weight"]))
            rows = {tuple(r["diagram"]):r for r in products["additional_cartan_diagrams"]}
            if detected.keys() - full.keys() != rows.keys():
                raise ArithmeticError("The balanced weight covers a different set of new diagrams")
            for shape,row in rows.items():
                if detected[shape] != row["balanced_multiplicity"]:
                    raise ArithmeticError("The balanced product multiplicity differs")
                full[shape] = Counter({-1: row["negative"], 1: row["positive"]})
    return full, partial


def check(data, packet):
    cert = json.loads(packet.read_bytes())
    pins = cert["input_sha256"]
    for name, h in pins.items():
        if Path(name).name != name or sha256((data/name).read_bytes()).hexdigest() != h:
            raise ValueError(("The input digest differs", name))
    def get(name):
        if name not in pins:
            raise ValueError(("Unpinned character", name))
        return json.loads((data/name).read_bytes())
    n = cert["colours"]
    cutoff = {3: 30, 4: 28}[n]
    first = {3: 12, 4: 11}[n]
    ordinary = native_cochains(data/f"su{n}-cochains.csv.gz", n, cutoff)
    cochains = highest_columns(ordinary)
    full, partial = permanent_characters(n, cutoff, get, cochains, "su4-level23-one-dot.json" in pins)
    detected = {**full, **partial}
    ordinary_spaces = {}
    for w in ordinary:
        row = Counter()
        if sum(w) >= first:
            for s, m in branching(w).items():
                for p, h in detected.get(s, {}).items():
                    row[p] += m*h
                if s not in full:
                    row["target"] += m
                    if s[0] > 3:
                        row["source"] += m
        ordinary_spaces[w] = row
    spaces = highest_columns(ordinary_spaces)
    pages = get(f"su{n}-degree10-census.json")["remaining_charge_arrows"]
    last = get("su3-degree11-complete.json")["vanishing_through_level"] if n == 3 else None
    zero = set()
    screened = [k for k in pins if k.endswith("-first-order-taylor.json")]
    if screened:
        name, = screened
        bounds = get(name)
        base = get("su3-rotation-page-indices.json" if n==3 else "su4-one-dot-page-indices.json")
        expected = {(tuple(s),tuple(t)) for s,t in base["possible_arrows"] if t[0]-s[0]==1}
        actual = {(tuple(r["source"]),tuple(r["target"])) for r in bounds["arrows"]}
        if actual != expected or len(actual) != len(bounds["arrows"]) or bounds["colours"] != n:
            raise ValueError("The first-order certificate does not cover the earlier graph")
        zero = {(tuple(r["source"]),tuple(r["target"])) for r in bounds["arrows"] if r["rank_upper"]==0}
    components, edges = [], set()
    for w in sorted(cochains):
        orbit = next((part for part in components if w in part), None)
        if orbit is None:
            orbit = {w}
            components.append(orbit)
        for r in range(1, min(w[:2])+1):
            source = w[0]-r, w[1]-r, *(i+r for i in w[2:])
            j = 2*sum(w)+sum(w[:2])
            forbidden = j <= last.get(str(r), -1) if last is not None else pages.get(str(j), {}).get(str(r)) == 0
            if (forbidden or (source,w) in zero or source[:2] == (0,0) or not spaces[source]["source"]
                    or not spaces[w]["target"]):
                continue
            edges.add((source,w))
            prior = next(part for part in components if source in part)
            if prior is not orbit:
                orbit.update(prior)
                components.remove(prior)
    if (cutoff != cert["cutoff"] or len(ordinary) != cert["ordinary_charges"]
            or len(cochains) != cert["rotation_sectors"] or len(edges) != len(cert["possible_arrows"])
            or edges != {(tuple(s),tuple(t)) for s,t in cert["possible_arrows"]}):
        raise ArithmeticError("The admissible quantum differentials differ")
    levels = defaultdict(Counter)
    interacting = {}
    for component in components:
        w = min(component)
        j, dim = 2*sum(w)+sum(w[:2]), sum(weights(w).values())
        totals = levels[j]
        totals.update(components=1, rotation_sectors=len(component), coupled_components=int(len(component)>1))
        parities = {}
        for p in (-1, 1):
            even = odd = fixed_even = fixed_odd = 0
            for u in component:
                if sum(weights(u).values()) != dim or 2*sum(u)+sum(u[:2]) != j:
                    raise ArithmeticError("Inequivalent physical rotations were combined")
                a = sum(v for (y,c),v in cochains[u].items() if p == c and (y-sum(u))%2 == 0)
                b = sum(v for (y,c),v in cochains[u].items() if p == c and (y-sum(u))%2 == 1)
                sign = p*(-1)**sum(u)
                fixed = sign*(a-b) if sum(u)<first else spaces[u][p]
                if fixed < 0 or fixed > (a if sign == 1 else b):
                    raise ArithmeticError("The fixed classes exceed the available native cochains")
                even += a
                odd += b
                fixed_even += fixed if sign == 1 else 0
                fixed_odd += fixed if sign == -1 else 0
            pairs = min(even-fixed_even, odd-fixed_odd)
            lower = even+odd-2*pairs
            parities[str(p)] = dict(euler=even-odd, protected_even=fixed_even, protected_odd=fixed_odd, lower=lower)
            totals.update(index_lower=dim*abs(even-odd), protected=dim*(fixed_even+fixed_odd), permanent_lower=dim*lower)
        if len(component)>1:
            interacting[tuple(sorted(component))] = (j, dim, parities)
    declared = {tuple(map(tuple,row["weights"])): (row["level"],row["rotation_dimension"],row["parities"])
                for row in cert["coupled_components"]}
    if (len(declared) != len(cert["coupled_components"]) or interacting != declared
            or {str(j): dict(b) for j,b in levels.items()} != cert["levels"]
            or sum(b["permanent_lower"] for b in levels.values()) != cert["window_lower"]):
        raise ArithmeticError("The independent protected characters or residual dimensions differ")
    return dict(colours=n, packet_sha256=sha256(packet.read_bytes()).hexdigest(), native_rows=sum(map(len,ordinary.values())),
                components=len(components), orders=dict(sorted(Counter(t[0]-s[0] for s,t in edges).items())),
                window_lower=cert["window_lower"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--packet", type=Path, required=True)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.data, args.packet)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The review receipt differs")
    print(result["colours"], result["components"], result["window_lower"])
