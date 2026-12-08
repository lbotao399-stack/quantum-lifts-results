"""Count permanent SU(3) Taylor classes detected by degree-eleven Cartan minors."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from cartan_target_support import archive_weights
from cartan_taylor import tested_axes
from degree_ten_census import calculate as degree_ten
from frontier import blocks, CUTOFFS
from review_schur_census import coefficients
from schur_census import characters
from schur_characters import branching
from schur_survivors import diagram_indices, parity_index


def read(path):
    return json.loads(path.read_bytes())


def calculate(repository, data, replay=False, additional=None):
    ten_path = data / "su3-degree10-census.json"
    ten = read(ten_path)
    if json.loads(json.dumps(degree_ten(repository, data, 3))) != ten:
        raise ValueError("The preceding degree-ten calculation differs")
    layer = ten["degree_ten"]
    nine = next(r for r in read(data / "su3-schur-survivors.json")["degrees"] if r["degree"] == 9)
    if (nine["diagram_count"] != len(nine["detected"]) or
            layer["diagram_count"] != len(layer["detected"]) or
            layer["totals"]["permanent_lower"] != layer["totals"]["earlier_whole_charge_permanent"]):
        raise ValueError("The degree-ten window is incomplete")

    axes_path = data / "one-direction-census.json"
    axis_review_path = data / "one-direction-review.json"
    axes, axis_review = [next(r for r in read(f) if r["colours"] == 3)
                         for f in (axes_path, axis_review_path)]
    archives = [data / "su3-degree11-targets.zip"]
    if additional is not None:
        archives.append(additional)
    direct = set()
    for archive in archives:
        weights = archive_weights(repository, data, archive, 3, replay, "coefficients")
        if weights & direct:
            raise ValueError("Repeated degree-eleven charge certificate")
        direct.update(weights)
    if any(sum(w) != 11 for w in direct):
        raise ValueError("A native witness has the wrong Taylor degree")
    axis_weights = {w for w in tested_axes(axes, axis_review) if sum(w) == 11}
    witnesses = direct | axis_weights
    diagrams, table = coefficients(11, repository)
    axis_diagrams = {s for i, s in enumerate(diagrams) if s[0] >= 4
                     and any(table[w][i] for w in axis_weights)}
    if any(len(s) > 1 and s[1] != 1 for s in axis_diagrams):
        raise ArithmeticError("A one-direction charge contains a non-hook diagram")
    detected = {s: next(w for w in sorted(witnesses) if table[w][i])
                for i, s in enumerate(diagrams) if any(table[w][i] for w in witnesses)}
    cochain_path = data / "su3-cochains.csv.gz"
    cochains = characters(cochain_path, 11)
    registered = {r[2:7] for r in blocks(3, CUTOFFS[3]) if r[-2:] == (0, 1)}
    indices = {w: parity_index(row, 11) for w, row in cochains.items() if sum(w) == 11}
    if set(indices) != {w for w in registered if sum(w) == 11}:
        raise ValueError("Missing ordinary degree-eleven character")
    inversion, det, pairs = diagram_indices(diagrams, table, indices)
    dimensions = dict(zip(diagrams, pairs, strict=True))
    if any(min(dimensions[s]) < 0 for s in detected):
        raise ArithmeticError("A detected diagram has negative cohomology")

    hooks_path = data / "su3-taylor-hooks.json"
    hooks = read(hooks_path)
    if hooks["theorem_sha256"] != ten["cartan_theorem_sha256"]:
        raise ValueError("The two lower bounds use different Cartan theorems")
    old = hooks["incoming_bounds"]["11"]
    prior = (old["previous_bmn_lower"] + old["maximal_classes"] - old["previous_maximal_lower"]
             + old["additional_bmn_lower"] + hooks["by_degree"]["11"]["classes"])
    by_level = defaultdict(Counter)
    totals = Counter()
    exact = set()
    for w, index in indices.items():
        multiplicities = branching(w)
        parity = [sum(mult * dimensions[s][i] for s, mult in multiplicities.items() if s in detected)
                  for i in (0, 1)]
        if multiplicities.keys() <= detected.keys():
            if parity != index:
                raise ArithmeticError("A complete charge misses its parity index")
            exact.add(w)
        for counts in (totals, by_level[22 + sum(w[:2])]):
            counts.update(charges=1, exact_charges=int(w in exact), negative=parity[0], positive=parity[1])
            counts["narrow"] += sum(m * sum(dimensions[s]) for s, m in multiplicities.items()
                                    if s in detected and s[0] <= 3)
            counts["wide_hooks"] += sum(m * sum(dimensions[s]) for s, m in multiplicities.items()
                                        if s in detected and s[0] >= 4 and (len(s) == 1 or s[1] == 1))
            counts["axis_wide_hooks"] += sum(m * sum(dimensions[s]) for s, m in multiplicities.items()
                                             if s in axis_diagrams)
    if (totals["narrow"] != old["bmn_closed"] or
            totals["axis_wide_hooks"] != hooks["by_degree"]["11"]["classes"]):
        raise ArithmeticError("Taylor multiplicities differ from the derivative-free or current-algebra calculation")
    for archive in archives:
        with ZipFile(archive) as packets:
            for member in packets.namelist():
                if member.endswith("/review.json"):
                    review = json.loads(packets.read(member))
                    w = tuple(review["weight"])
                    if w not in exact or review["cohomology"] != sum(indices[w]):
                        raise ArithmeticError("A native Cartan minor disagrees with the complete character")

    bmn_path = data / "su3-bmn-sources.json"
    bmn = read(bmn_path)
    physical = {}
    cumulative = ten["level22"]["cumulative_permanent"]
    for j in (23, 24):
        weights = {w for w in registered if 2*sum(w) + sum(w[:2]) == j}
        lower = {w for w in weights if sum(w) <= 10}
        pure = {w for w in weights if sum(w) > 11 and w[:2] == (0, 0)}
        complete = lower | (weights & exact) | pure
        previous = sum(sum(parity_index(cochains[w], sum(w))) for w in lower)
        row = by_level[j]
        closed = 0
        if pure:
            source = bmn["by_level"][str(j)]
            if len(pure) != source["ordinary_charges"] or source["classical"] != source["gravitons"] + source["threshold"]:
                raise ArithmeticError("Incomplete derivative-free source")
            closed = source["classical"]
        count = previous + row["negative"] + row["positive"] + closed
        physical[j] = dict(registered_charges=len(weights), complete_charges=len(complete),
                           below_eleven=previous, degree_eleven=row["negative"] + row["positive"],
                           derivative_free_above_eleven=closed, permanent_lower=count)
        if complete == weights and cumulative is not None:
            cumulative += count
            physical[j]["cumulative_permanent"] = cumulative
        else:
            cumulative = None

    arrows = defaultdict(Counter)
    for w in registered:
        level = 2*sum(w) + sum(w[:2])
        for r in range(1, min(w[2:]) + 1):
            target = (w[0]+r, w[1]+r, *(i-r for i in w[2:]))
            if target not in registered:
                raise ValueError("A differential left the registered window")
            arrows[level][r] += int(w[:2] != (0, 0) and sum(target) > 10 and target not in exact)
    for j, orders in arrows.items():
        if any(k > ten["remaining_charge_arrows"][str(j)][str(r)] for r, k in orders.items()):
            raise ArithmeticError("Adding Cartan witnesses lost an exclusion")
    permanent = totals["negative"] + totals["positive"]
    sources = (ten_path, axes_path, axis_review_path, *archives, cochain_path, hooks_path, bmn_path)
    return dict(colours=3, cutoff=CUTOFFS[3], degree=11,
                input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sources},
                cartan_theorem_sha256=ten["cartan_theorem_sha256"],
                inversion_charges=inversion, character_determinant=det, diagram_count=len(diagrams),
                detected=[dict(diagram=s, weight=w, negative=dimensions[s][0], positive=dimensions[s][1])
                          for s,w in detected.items()], totals=dict(totals),
                by_level=dict(sorted(by_level.items())), physical=physical,
                remaining_charge_arrows=dict(sorted(arrows.items())),
                previous_degree_eleven_lower=prior, degree_eleven_permanent_lower=permanent,
                full_window_permanent_lower=ten["full_window_permanent_lower"] + max(0, permanent-prior))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--replay", action="store_true", help="Rebuild the native degree-eleven minors")
    parser.add_argument("--additional", type=Path, help="A disjoint archive of reviewed degree-eleven charges")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.replay, args.additional)
    payload = (json.dumps(record, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify.read_bytes() != payload:
        raise ArithmeticError("The three-colour degree-eleven certificate differs")
    print(len(record["detected"]), record["degree_eleven_permanent_lower"], record["full_window_permanent_lower"])
