"""Count certified permanent products and translations at a complete physical level."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from frontier import blocks
from orbit_level import dimensions
from review_orbit_level import THEOREM_SHA256
from schur_characters import branching


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def member(path, name):
    with ZipFile(path) as archive:
        return json.loads(archive.read(name))


def closed_parents(data, n, last):
    base = data / f"su{n}-through16.zip"
    pin = digest(base)
    quantum = [data / f"su{n}-quantum-through16.zip"]
    science = [base]
    if last == 17:
        increment = data / f"su{n}-level17.zip"
        ext = member(increment, "extension.json")
        if (ext["colours"], ext["level"], ext["base_sha256"]) != (n, 17, pin):
            raise ValueError("The level-17 extension has different parents")
        pin = ext["full_sha256"]
        science.append(increment)
        quantum.append(data / f"su{n}-quantum-level17.zip")
    checked = data / f"su{n}-through{last}-review.json"
    classical = json.loads(checked.read_bytes())
    if (classical["colours"], classical["through"], classical["sha256"]) != (n, last, pin):
        raise ValueError("The reviewed classical parents differ")
    expected = {r["level"]: r.get("cohomology", 0) for r in classical["levels"]}
    if set(expected) != {r[1] for r in blocks(n, last)}:
        raise ValueError("The classical parent census omits a level")
    seen = set()
    for path, source in zip(quantum, science, strict=True):
        summary = member(path, "levels.json")
        if summary["colours"] != n or summary["classical_sha256"] != digest(source):
            raise ValueError("The quantum calculation uses different classical data")
        for row in summary["levels"]:
            j = row["level"]
            if j in seen or expected[j] != row["classical"] or expected[j] != row["permanent"]:
                raise ValueError("A parent class lacks a permanent representative")
            seen.add(j)
    if seen != expected.keys():
        raise ValueError("Missing perturbative parent calculation")
    return pin, {p.name: digest(p) for p in [checked, *science, *quantum]}


def calculate(repository, data, n, level):
    theorem = repository / "algorithms/perturbative_cartan_targets.md"
    if digest(theorem) != THEOREM_SHA256:
        raise ValueError("The pagewise Cartan theorem differs")
    base, pins = closed_parents(data, n, level - 3)
    span = data / f"su{n}-level{level}-span.zip"
    review = data / f"su{n}-level{level}-span-review.json"
    support = data / f"su{n}-cartan-target-support.json"
    counts = data / f"su{n}-cochains.csv.gz"
    checked = json.loads(review.read_bytes())
    known = json.loads(support.read_bytes())
    pins.update({p.name: digest(p) for p in (span, review, support, counts)})
    if (checked["archive_sha256"] != pins[span.name] or known["colours"] != n
            or known["theorem_sha256"] != THEOREM_SHA256
            or any(digest(data / k) != v for k, v in known["input_sha256"].items())):
        raise ValueError("The supporting certificates use different inputs")
    diagrams = {int(q): {tuple(r["diagram"]) for r in entries}
                for q, entries in known["detected"].items()}
    cochains = dimensions(data, n, level)
    covered = set()
    totals = Counter()
    with ZipFile(span) as archive:
        manifest = json.loads(archive.read("level.json"))
        if (manifest["colours"], manifest["level"], manifest["inputs"]) != (
                n, level, dict(base_sha256=base, character_sha256=pins[counts.name])):
            raise ValueError("The dressing archive uses different parent classes")
        for family in manifest["representatives"]:
            cert = json.loads(archive.read(family["member"]))
            w = tuple(cert["weight"])
            sizes = Counter()
            for sector in cert["nonzero_sectors"]:
                y, p, h = sector["length"], sector["parity"], sector["dimension"]
                if p != (-1)**y or not 0 < sector["determinant"] < manifest["prime"]:
                    raise ValueError("Invalid Cartan minor or conjugation parity")
                sizes[p] += h
            for v in map(tuple, family["orbit"]):
                if v in covered or cochains[v] != cochains[w]:
                    raise ValueError("Overlapping or inequivalent orbit members")
                covered.add(v)
                for p in (-1, 1):
                    index = sum(p*(-1)**y*f for (y, c), (_, f) in cochains[v].items() if c == p)
                    if index != sizes[p]:
                        raise ArithmeticError("The independent cycles miss the parity-refined index")
                exact = sum(v) <= 8 or set(branching(v)) <= diagrams.get(sum(v), set())
                totals.update(ordinary_charges=1, permanent_lower=sizes.total(),
                              registered_blocks=len(cochains[v]), exact_charges=int(exact),
                              classes_in_exact_charges=sizes.total() if exact else 0)
    prior = known["by_level"][str(level)]
    if (covered != set(cochains) or totals["ordinary_charges"] != checked["ordinary_charges"]
            or totals["registered_blocks"] != checked["dimensions"]["registered_blocks"]
            or totals["permanent_lower"] != checked["dimensions"]["dimension"]
            or totals["exact_charges"] != prior["certified_charges"]
            or totals["classes_in_exact_charges"] != prior["cohomology"]):
        raise ArithmeticError("The level census or Taylor projection disagrees")
    return dict(colours=n, level=level, parent_through=level-3, theorem_sha256=THEOREM_SHA256,
                input_sha256=pins, **totals)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = [calculate(a.repository.resolve(), a.data, n, j) for n in (3, 4) for j in (19, 20)]
    payload = (json.dumps(result, indent=2) + "\n").encode()
    if a.out:
        a.out.write_bytes(payload)
    elif a.verify.read_bytes() != payload:
        raise ArithmeticError("The permanent-class counts differ")
    for row in result:
        print(row["colours"], row["level"], row["permanent_lower"], row["exact_charges"])
