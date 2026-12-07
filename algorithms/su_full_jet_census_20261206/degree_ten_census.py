"""Propagate the additional degree-ten Cartan minors and close the level-21 dressing census."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from cartan_target_support import calculate as cartan_support
from dressed_survivors import closed_parents
from orbit_level import PERMUTATIONS, dimensions, rename_weight
from schur_characters import branching
from schur_survivors import degree_layers


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def level21(data, n, cartan):
    parents = data / f"su{n}-level18-parents-review.json"
    archive = data / f"su{n}-level21-span.zip"
    review = data / f"su{n}-level21-span-review.json"
    earlier = data / f"su{n}-level18-review.json"
    parent, checked, base = map(read, (parents,review,earlier))
    base17, _ = closed_parents(data,n,17)
    if (parent["colours"] != n or parent["through"] != 18 or base["colours"] != n
            or parent["through17_sha256"] != base17
            or parent["input_sha256"].get(earlier.name) != digest(earlier)
            or any(digest(data/name) != pin for name,pin in parent["input_sha256"].items())
            or parent["charges"] != base["ordinary_charges"] or base["fortuitous"] != 0
            or parent["cohomology"] != base["cohomology"] or base["cohomology"] != base["permanent"]
            or (checked["colours"], checked["level"], checked["archive_sha256"]) != (n,21,digest(archive))):
        raise ValueError("The permanent parents or the level-21 dressing review differ")
    native = dimensions(data,n,21)
    seen = set()
    totals = Counter()
    with ZipFile(archive) as z:
        manifest = json.loads(z.read("level.json"))
        pins = dict(base_sha256=parent["representative_sha256"],
                    character_sha256=digest(data / f"su{n}-cochains.csv.gz"))
        if (manifest["inputs"] != pins or manifest["colours"] != n or manifest["level"] != 21
                or manifest["prime"] != 1000003 or z.testzip()):
            raise ValueError("The level-21 representatives use different parent data")
        for entry in manifest["representatives"]:
            packet = json.loads(z.read(entry["member"]))
            w = tuple(packet["weight"])
            orbit = {rename_weight(w,*s) for s in PERMUTATIONS}
            if (packet["inputs"] != pins or packet["colours"] != n or orbit & seen
                    or orbit != set(map(tuple,entry["orbit"])) or len(orbit) != len(entry["orbit"])):
                raise ValueError("Overlapping or unequal level-21 orbits")
            subspaces = Counter()
            for row in packet["nonzero_sectors"]:
                h, proper, translated, common = (row[k] for k in ("dimension","products","translations","intersection"))
                if (not 0 <= common <= min(proper,translated) or h != proper+translated-common
                        or row["parity"] != (-1)**row["length"] or not 0 < row["determinant"] < manifest["prime"]):
                    raise ArithmeticError("Invalid dressing space or intersection")
                subspaces[row["parity"]] += h
                totals.update(nonzero=len(orbit), dimension=len(orbit)*h, products=len(orbit)*proper,
                              translations=len(orbit)*translated, intersection=len(orbit)*common)
            for v in orbit:
                for parity in (-1,1):
                    index = sum(parity*(-1)**y*f for (y,c),(_,f) in native[v].items() if c == parity)
                    if subspaces[parity] != index:
                        raise ArithmeticError("Dressing ranks miss the length and parity character")
                totals["registered_blocks"] += len(native[v])
            seen.update(orbit)
    if (seen != set(native) or len(seen) != checked["ordinary_charges"] or totals != checked["dimensions"]
            or totals != manifest["dimensions"]):
        raise ArithmeticError("The level-21 dressing and character totals differ")
    if (cartan["certified_charges"] != len(seen) or cartan["permanent_charges"] != len(seen)
            or cartan["permanent"] != totals["dimension"] or cartan["registered_blocks"] != totals["registered_blocks"]):
        raise ArithmeticError("An unresolved level-21 Cartan kernel prevents a full census")
    return dict(ordinary_charges=len(seen), dominant_charges=checked["dominant_charges"],
                **totals, fortuitous=0, quotient_by_products_and_translations=0,
                permanent=totals["dimension"],
                input_sha256={p.name:digest(p) for p in (parents,archive,review,earlier)})


def calculate(repository, data, n, replay=False):
    extension = data / f"su{n}-degree10-targets.zip"
    support = cartan_support(repository,data,n,replay,extension)
    layers = degree_layers(repository,data,n,support)
    prior = data / f"su{n}-schur-survivors.json"
    hooks_file = data / f"su{n}-taylor-hooks.json"
    baseline = read(prior)
    hooks = read(hooks_file)
    if (baseline["support_sha256"] != digest(data / f"su{n}-cartan-target-support.json")
            or hooks["colours"] != n or hooks["theorem_sha256"] != support["theorem_sha256"]
            or any(digest(data/name) != pin for name,pin in hooks["input_sha256"].items())
            or sorted(layer["degree"] for layer in layers) != [9,10]):
        raise ValueError("The previous degree ranges or permanence bounds differ")
    old = {r["degree"]:r for r in baseline["degrees"]}
    new = {r["degree"]:r for r in layers}
    if new[9]["totals"] != old[9]["totals"]:
        raise ArithmeticError("The extension changed degree nine")
    gain = new[10]["totals"]["permanent_lower"] - old[10]["totals"]["permanent_lower"]
    if gain < 0:
        raise ArithmeticError("The degree-ten extension lost certified classes")
    census = level21(data,n,support["by_level"][21])
    previous = read(data/f"su{n}-through17-review.json")
    dressed = read(data/"dressed-survivors.json")
    lower = sum(r.get("cohomology",0) for r in previous["levels"])
    lower += read(data/f"su{n}-level18-review.json")["permanent"]
    prior_levels = [r for r in dressed if r["colours"] == n]
    if {r["level"] for r in prior_levels} != {19,20} or len(prior_levels) != 2 or any(
            r["exact_charges"] != r["ordinary_charges"] or r["classes_in_exact_charges"] != r["permanent_lower"]
            for r in prior_levels):
        raise ArithmeticError("The previous physical levels are incomplete")
    lower += sum(r["permanent_lower"] for r in prior_levels)
    census["cumulative_permanent"] = lower + census["permanent"]
    # At level 22 only a derivative-free charge can have Taylor degree eleven.
    # Such a source has no incoming perturbative arrow. Its closed classes were
    # independently counted in the complete derivative-free window.
    degree22 = dimensions(data,n,22)
    pure = {w for w in degree22 if not any(w[:2])}
    if pure != {(0,0,i,j,11-i-j) for i in range(12) for j in range(12-i)}:
        raise ArithmeticError("Incomplete derivative-free level-22 inventory")
    tested = {q:{tuple(item["diagram"]) for item in terms} for q,terms in support["detected"].items()}
    dotted = {w for w in degree22 if w not in pure and (
        sum(w) <= 8 or set(branching(w)) <= tested.get(sum(w),set()))}
    verified = support["by_level"][22]
    bmn = read(data/f"su{n}-bmn-sources.json")["by_level"]["22"]
    if (dotted & pure or any(sum(w) > 10 for w in degree22 if w not in pure)
            or len(dotted) != verified["permanent_charges"] or len(pure) != bmn["ordinary_charges"]
            or verified["permanent"] != verified["cohomology"]
            or bmn["threshold"] or bmn["gravitons"] != bmn["classical"]):
        raise ArithmeticError("The dotted and derivative-free level-22 counts disagree")
    level22 = dict(registered_charges=len(degree22), complete_charges=len(dotted|pure),
                   dotted_permanent=verified["permanent"], derivative_free_permanent=bmn["classical"])
    if dotted|pure == set(degree22):
        level22["permanent"] = verified["permanent"] + bmn["classical"]
        level22["cumulative_permanent"] = census["cumulative_permanent"] + level22["permanent"]
    return dict(colours=n, cutoff=hooks["cutoff"], input_sha256={
                    **support["input_sha256"], prior.name:digest(prior),hooks_file.name:digest(hooks_file),
                    "dressed-survivors.json":digest(data/"dressed-survivors.json"),
                    f"su{n}-through17-review.json":digest(data/f"su{n}-through17-review.json")},
                cartan_theorem_sha256=support["theorem_sha256"], degree_ten=new[10], level21=census,
                level22=level22,
                previous_full_window_lower=hooks["combined_permanent_lower"], additional_permanent=gain,
                full_window_permanent_lower=hooks["combined_permanent_lower"]+gain,
                eligible_charge_arrows=support["eligible_charge_arrows"],
                remaining_charge_arrows=support["after_derivative_free_sources"],
                fourth_order_sources=support["fourth_order_sources"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours", type=int, choices=(3,4), required=True)
    parser.add_argument("--replay", action="store_true", help="Recompute all native endpoint determinants")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    packet = calculate(args.repository.resolve(),args.data,args.colours,args.replay)
    raw = (json.dumps(packet,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The level-21 or Taylor-degree certificate differs")
    print(args.colours, len(packet["degree_ten"]["detected"]), packet["level21"]["permanent"],
          packet["full_window_permanent_lower"])
