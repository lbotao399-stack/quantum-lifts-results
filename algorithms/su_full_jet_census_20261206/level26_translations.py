"""Determine both translation images at every three-colour level-26 weight and length."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
from zipfile import ZipFile

from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, dimensions, rename_weight
from schur_survivors import parity_index


def parent_lengths(data, level, pins, *, products=False, colours=3):
    stem = f"su{colours}-level{level}-span"
    review = read(data / (stem + "-review.json"))
    archive = data / (stem + ".zip")
    ordinary = dimensions(data, colours, level)
    result = {}
    with ZipFile(archive) as z:
        scope = json.loads(z.read("level.json"))
        members = [entry["member"] for entry in scope["representatives"]]
        if (review["archive_sha256"] != pins[archive.name]
                or scope["inputs"]["character_sha256"] != pins[f"su{colours}-cochains.csv.gz"]
                or scope["dimensions"] != review["dimensions"] or scope["prime"] != 1000003
                or any((v["colours"], v["level"], v["ordinary_charges"]) != (colours, level, len(ordinary))
                       for v in (scope, review))
                or len(set(members)) != len(members) or len(members) != review["dominant_charges"]
                or sorted(z.namelist()) != sorted(["level.json", *members])):
            raise ValueError("The reviewed parent archive differs from its native scope")
        for entry in scope["representatives"]:
            packet = json.loads(z.read(entry["member"]))
            w = tuple(packet["weight"])
            orbit = {rename_weight(w, *permutation) for permutation in PERMUTATIONS}
            if (packet["colours"] != colours or packet["inputs"] != scope["inputs"]
                    or sorted(orbit) != sorted(map(tuple, entry["orbit"])) or orbit & result.keys()):
                raise ValueError("Invalid parent charge orbit")
            lengths, proper = Counter(), Counter()
            for row in packet["nonzero_sectors"]:
                y, h = row["length"], row["dimension"]
                if (y in lengths or row["parity"] != (-1)**y or h <= 0
                        or h != row["products"] + row["translations"] - row["intersection"]
                        or not 0 <= row["intersection"] <= min(row["products"], row["translations"]) <= h
                        or not 0 < row["determinant"] < scope["prime"]):
                    raise ArithmeticError("A parent sector lacks its full diagonal minor")
                lengths[y] = h
                proper[y] = row["products"]
            parities = [sum(h for y, h in lengths.items() if (-1)**y == sign) for sign in (-1, 1)]
            for weight in orbit:
                if parities != parity_index(ordinary[weight], sum(weight)):
                    raise ArithmeticError("The Cartan-detected parents miss a parity index")
                result[weight] = proper if products else lengths
    measured = review["dimensions"]["products" if products else "dimension"]
    if (set(result) != set(ordinary)
            or sum(sum(v.values()) for v in result.values()) != measured):
        raise ArithmeticError("Incomplete translation parent level")
    return result


def calculate(data, mixed_path):
    names = ["su3-cochains.csv.gz", "su3-dressing-characters.json", "su3-dressing-characters-review.json",
             "su3-degree11-complete.json", "su3-levels25-26-indices.json"]
    names += [f"su3-level{level}-span{suffix}" for level in (20, 23) for suffix in (".zip", "-review.json")]
    pins = {name: digest(data / name) for name in names}
    mixed = read(mixed_path)
    character, review, pages, indices = [read(data / k) for k in names[1:5]]
    if (review["packet_sha256"] != pins[names[1]]
            or any(digest(data / k) != v for k, v in mixed["input_sha256"].items())
            or mixed["input_sha256"][names[1]] != pins[names[1]]
            or indices["input_sha256"][names[3]] != pins[names[3]]
            or min(pages["vanishing_through_level"].values()) < 26
            or (mixed["colours"], mixed["level"], mixed["weight"], mixed["saturated"])
               != (3, 26, [1, 1, 4, 3, 3], True)):
        raise ValueError("The balanced mixed calculation, Taylor characters or page cutoff differs")
    single = parent_lengths(data, 23, pins)
    both = parent_lengths(data, 20, pins)
    ordinary = dimensions(data, 3, 26)
    corner = {r["length"]: r for r in mixed["lengths"]}
    if (len(corner) != len(mixed["lengths"])
            or mixed["mixed_charges"] != sum(w[:2] == (1, 1) for w in ordinary)):
        raise ValueError("Incomplete mixed translation scope")
    zero = Counter()
    counts = defaultdict(Counter)
    weights = []
    for w, cochains in sorted(ordinary.items()):
        plus, minus, *theta = w
        left = single[plus-1, minus, *theta] if plus else zero
        right = single[plus, minus-1, *theta] if minus else zero
        common = both[plus-1, minus-1, *theta] if plus and minus else zero
        ranks = []
        for y in range(sum(w) + 1):
            rank = left[y] + right[y] - common[y]
            if not 0 <= common[y] <= min(left[y], right[y]) or rank > cochains[y, (-1)**y][1]:
                raise ArithmeticError(("Impossible translation rank", w, y))
            if list(w) == mixed["weight"]:
                if y in corner:
                    r = corner[y]
                    if ((r["parity"], r["single"], r["single"], r["common"], r["lower"], r["upper"])
                            != ((-1)**y, left[y], right[y], common[y], rank, rank)
                            or not 0 < r["determinant"] < 1000003):
                        raise ArithmeticError("The two differential images miss the native mixed determinant")
                elif left[y] or right[y] or common[y]:
                    raise ValueError("A mixed translation length has no native determinant")
            ranks.append(rank)
        weights.append(dict(weight=w, by_length=ranks))
        counts[sum(w)].update(charges=1, plus=left.total(), minus=right.total(),
                              common=common.total(), translations=sum(ranks))
    for layer in character["degrees"]:
        q = layer["degree"]
        if counts[q]["translations"] != layer["by_level"]["26"]["translations"]:
            raise ArithmeticError("The translation count differs from the reviewed lower-degree character")
    total = sum(counts.values(), Counter())
    level = indices["levels"]["26"]
    if (total["plus"] != sum(v.total() for v in single.values()) or total["minus"] != total["plus"]
            or total["common"] != sum(v.total() for v in both.values())
            or total["charges"] != level["charges"]):
        raise ArithmeticError("The two translated copies or their common parents are incomplete")
    pins[mixed_path.name] = digest(mixed_path)
    return dict(colours=3, level=26, input_sha256=dict(sorted(pins.items())), charges=weights,
                by_degree=dict(sorted(counts.items())), total=dict(total),
                quotient_by_translations_lower=level["permanent_lower"] - total["translations"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    p.add_argument("--mixed", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = calculate(a.data, a.mixed)
    raw = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The level-26 translation ranks differ")
    print(result["total"], flush=True)
