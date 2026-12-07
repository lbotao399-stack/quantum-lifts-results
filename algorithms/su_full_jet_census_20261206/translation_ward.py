"""Compute translated cohomology and its intersection with proper products by the jet Ward identity."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from degree_ten_census import digest, read
from level26_translations import parent_lengths
from low_levels import native
from taylor_dressing_characters import predecessor


def native_identities(repository):
    native(repository)
    from fortuity.full.letters import Q_letter, letters_up_to

    def lower(letter, direction, include_other):
        a, b, flavours = letter
        order = letter[direction]
        if not order:
            return 0, letter
        c = order - 1 + len(flavours) + (letter[1-direction] if include_other else 0)
        return c, (a - int(direction == 0), b - int(direction == 1), flavours)

    def raise_letter(letter, direction):
        a, b, flavours = letter
        return letter[direction] + 1, (a + int(direction == 0), b + int(direction == 1), flavours)

    tests = Counter()
    for letter in letters_up_to(10, 10):
        if 3 * sum(letter[:2]) + 2 * len(letter[2]) > 30:
            continue
        for direction in (0, 1):
            for include_other in (False, True):
                c, lowered = lower(letter, direction, include_other)
                before, after = Counter(), Counter()
                if c:
                    for k, left, right in Q_letter(lowered):
                        before[left, right] += c*k
                for k, left, right in Q_letter(letter):
                    u, x = lower(left, direction, include_other)
                    v, y = lower(right, direction, include_other)
                    after[x, right] += k*u
                    after[left, y] += k*v
                if before != after:
                    raise ArithmeticError(("The quadratic coordinate change fails on Q0", letter, direction))
                tests["lowering_differential"] += 1
                for other in ((direction,) if include_other else (0, 1)):
                    a, s = raise_letter(letter, other)
                    b, t = lower(s, direction, include_other)
                    bracket = Counter({t: a*b})
                    if c:
                        d, v = raise_letter(lowered, other)
                        bracket[v] -= c*d
                    weight = 2*letter[direction] + len(letter[2]) + (letter[1-direction] if include_other else 0)
                    if bracket != Counter({letter: weight if other == direction else 0}):
                        raise ArithmeticError(("The lowering/translation commutator differs", letter, direction, other))
                    tests["translation_commutators"] += 1
    return dict(tests)


def measured_blocks(data, n, pins):
    small = read(data / f"su{n}-schur8.json")
    large = read(data / f"su{n}-dressing-characters.json")
    if (small["columns"] != ["stable_cochains", "finite_cochains", "cohomology", "stable_image", "products"]
            or large["input_sha256"][f"su{n}-schur8.json"] != pins[f"su{n}-schur8.json"]):
        raise ValueError("The cohomology and proper-product multiplicity columns differ")
    cohomology, products = {}, {}
    for layer in small["degrees"]:
        q = layer["degree"]
        if q not in (7, 8):
            continue
        cohomology[q], products[q] = {}, {}
        for shape, values in zip(layer["diagrams"], layer["multiplicities"], strict=True):
            h, p = [0]*(q+1), [0]*(q+1)
            for i, (y, _) in enumerate(layer["coordinates"]):
                h[y] += values[5*i+2]
                p[y] += values[5*i+4]
            cohomology[q][tuple(shape)], products[q][tuple(shape)] = h, p
    tested = set()
    for layer in large["degrees"]:
        q = layer["degree"]
        cohomology[q] = {tuple(b["diagram"]): b["cohomology"] for b in layer["diagrams"]}
        products[q] = {tuple(b["diagram"]): b["products"] for b in layer["diagrams"]}
        if q-1 not in cohomology or q-2 not in cohomology:
            raise ValueError("Incomplete parent characters")
        for name, pin in large["input_sha256"].items():
            if not name.endswith("-span.zip"):
                continue
            archive = data / name
            if digest(archive) != pin:
                raise ValueError(("Native dressing archive changed", name))
            with ZipFile(archive) as z:
                scope = json.loads(z.read("level.json"))
                for entry in scope["representatives"]:
                    packet = json.loads(z.read(entry["member"]))
                    w = tuple(packet["weight"])
                    if sum(w) != q:
                        continue
                    measured = {r["length"]: (r["translations"], r["intersection"])
                                for r in packet["nonzero_sectors"]}
                    for y in range(q+1):
                        key = (w, y)
                        if key in tested:
                            raise ValueError("Repeated native block")
                        ranks = tuple(predecessor(table, w, (1,0), y) + predecessor(table, w, (0,1), y)
                                      - predecessor(table, w, (1,1), y) for table in (cohomology, products))
                        if ranks != measured.get(y, (0, 0)):
                            raise ArithmeticError(("Native translation or product intersection differs", w, y))
                        tested.add(key)
    return len(tested)


def level_totals(data, n, pins):
    def load(name):
        path = data / f"su{n}-{name}.json"
        pins[path.name] = digest(path)
        return read(path)

    previous = load("through17-review")
    history = {r["level"]: r for r in previous["levels"]}
    history[18] = load("level18-review")
    for j in range(19, 24 if n == 3 else 23):
        history[j] = load(f"level{j}-span-review")["dimensions"]
    if n == 3:
        history[24] = load("level24-dressings")["full"]
        history[25] = load("level25-complete")["full"]
    end = max(history)
    counts = {}
    for j, r in history.items():
        h = r.get("dimension", r.get("cohomology", r.get("permanent", 0)))
        counts[j] = (h, r.get("products", 0))
    results = {}
    for j in range(7, end + 4):
        single, proper = counts[j-3]
        both, double_proper = counts.get(j-6, (0, 0))
        translations = 2*single - both
        intersection = 2*proper - double_proper
        if not 0 <= intersection <= translations:
            raise ArithmeticError(("Invalid image dimensions", n, j))
        if j <= end:
            measured = history[j]
            if (translations, intersection) != (measured.get("translations", 0), measured.get("intersection", 0)):
                raise ArithmeticError(("Whole-level native ranks differ", n, j))
        else:
            results[j] = dict(single=single, common=both, single_products=proper, common_products=double_proper,
                              translations=translations, intersection=intersection,
                              translations_mod_products=translations-intersection)
    return results, end - 6


def calculate(repository, data):
    names = ["su3-cochains.csv.gz", "su3-level26-translations.json"]
    names += [f"su{n}-{suffix}.json" for n in (3, 4) for suffix in ("schur8", "dressing-characters")]
    names += [f"su3-level{j}-span{suffix}" for j in (20, 23) for suffix in (".zip", "-review.json")]
    pins = {name: digest(data / name) for name in names}
    checks = native_identities(repository)
    results = {}
    for n in (3, 4):
        totals, checks[f"su{n}_whole_levels"] = level_totals(data, n, pins)
        checks[f"su{n}_dominant_charge_lengths"] = measured_blocks(data, n, pins)
        results[n] = totals

    original = read(data / "su3-level26-translations.json")
    if any(original["input_sha256"][name] != pins[name] for name in names[-4:]):
        raise ValueError("Different level-26 parent spaces")
    single, both = (parent_lengths(data, j, pins, products=True) for j in (23, 20))
    zero = Counter()
    rows, total = [], 0
    for r in original["charges"]:
        plus, minus, *theta = r["weight"]
        p = single[plus-1, minus, *theta] if plus else zero
        m = single[plus, minus-1, *theta] if minus else zero
        c = both[plus-1, minus-1, *theta] if plus and minus else zero
        ranks = [p[y] + m[y] - c[y] for y in range(len(r["by_length"]))]
        if any(not 0 <= v <= t for v, t in zip(ranks, r["by_length"], strict=True)):
            raise ArithmeticError("The product intersection exceeds the full translation space")
        rows.append(dict(weight=r["weight"], intersection_by_length=ranks))
        total += sum(ranks)
    if (total != results[3][26]["intersection"] or original["total"]["translations"] != results[3][26]["translations"]
            or len(rows) != original["total"]["charges"]):
        raise ArithmeticError("The charge sum and the whole-level recurrence differ")
    return dict(input_sha256=dict(sorted(pins.items())), native_checks=checks,
                by_colours=results, su3_level26=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(), a.data)
    raw = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The Ward identity receipt differs")
    print(result["native_checks"], result["by_colours"], flush=True)
