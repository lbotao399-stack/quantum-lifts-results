"""Decide lower-level symplectic columns by adjacent native minors and Cartan products."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from characters import generate
from compressed_images import setup
from flavour_spectrum import flavour_weights
from highest_product_minor import certify, run as product_minor
from ordinary_colour import counts
from paired_sources import discover_bordered, review
from product_quotient import recipes_at
from review_three import weight_multiplicity


def encoded(value):
    return (json.dumps(value, separators=(",", ":")) + "\n").encode()


def calculate(repository, libraries, level, archive, create, scratch=None):
    characters = generate("Sp3", level)
    classes = setup(repository)
    names = set()

    def record(name, value):
        if name in names:
            raise ValueError("Repeated archive member")
        names.add(name)
        raw = encoded(value)
        if create:
            entry = ZipInfo(name, (2026, 12, 6, 0, 0, 0))
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, raw, compress_type=ZIP_DEFLATED, compresslevel=9)
        elif archive.read(name) != raw:
            raise ArithmeticError(f"The replay differs at {name}")

    record("characters.json", characters)
    dimensions = {}
    totals = [0] * (level // 3 + 1)
    columns = []
    entries = nonempty = 0
    for column in characters["columns"]:
        weight = tuple(column["weight"])
        tag = "-".join(map(str, weight))
        sizes = [b["dimension"] for b in column["blocks"]]
        products = []
        for spin, size in enumerate(sizes):
            if not size or not spin % 2:
                products.append(0)
                continue
            name = f"{tag}/{spin}-products.json"
            if create:
                packet = product_minor(repository, "Sp3", weight, spin, 24)
            else:
                saved = json.loads(archive.read(name))
                family, recipes = recipes_at("Sp3", weight, spin)
                allowed = set(recipes)
                if any(tuple(r) not in allowed for row in saved["witnesses"] for _, r in row):
                    raise ValueError("A proper product has the wrong sector")
                packet = certify("Sp3", family, saved["witnesses"], weight, spin)
            record(name, packet)
            products.append(packet["rank"])
        ranks = [0]
        for spin in range(1, len(sizes)):
            upper = sizes[spin-1] - ranks[-1] - products[spin-1]
            if upper < 0 or upper > sizes[spin]:
                raise ArithmeticError(f"Adjacent dimensions do not saturate at {weight}, {spin}")
            if upper:
                name = f"{tag}/{spin}-boundary.json"
                if create:
                    checkpoint = scratch / f"{level}-{tag}-{spin}.json" if scratch else None
                    packet = json.loads(checkpoint.read_bytes()) if checkpoint and checkpoint.exists() else None
                    def save(value):
                        tmp = checkpoint.with_suffix(".writing")
                        tmp.write_bytes(encoded(value))
                        tmp.replace(checkpoint)
                    if packet is None or packet["rank_lower"] < upper:
                        packet = discover_bordered(
                            "Sp3", column, spin, upper, 60000 if upper >= 1000 else 30000,
                            384 if upper >= 1000 else 96,
                            classes, libraries, prior=packet, extra_columns=32,
                            cache_bytes=192*1024**2 if upper >= 1000 else 0,
                            cache_directory=scratch, checkpoint=save if checkpoint else None,
                            screen_layouts=True, adapt_layouts=True)
                else:
                    packet = json.loads(archive.read(name))
                if (packet["group"], packet["level"], tuple(packet["highest_weight"]), packet["spin"]) != (
                        "Sp3", level, weight, spin):
                    raise ValueError("Mismatched native boundary")
                receipt = review(repository, libraries, packet)
                if receipt["outgoing_lower"] != upper:
                    raise ArithmeticError(f"The native minor at {weight}, {spin} falls below {upper}")
                record(name, packet)
                record(f"{tag}/{spin}-review.json", receipt)
                entries += receipt["joint_coordinates"]
            ranks.append(upper)
        cohomology = [n-r-q for n, r, q in zip(sizes, ranks, ranks[1:]+[0], strict=True)]
        if cohomology != products:
            raise ArithmeticError(f"The final spin at {weight} is unresolved")
        columns.append(dict(weight=weight, cochains=sizes, outgoing_ranks=ranks, cohomology=cohomology))
        dimensions[weight] = sizes
        nonempty += sum(v > 0 for v in sizes)
        dimension = sum(flavour_weights(weight).values())
        for spin, number in enumerate(cohomology):
            totals[spin] += dimension * number
    # Reconstruct all the ordinary cochain dimensions in a second colour calculation.
    for weight in dimensions:
        actual = counts("Sp3", weight)
        actual.extend([0] * (len(totals)-len(actual)))
        expected = [sum(weight_multiplicity(w, weight) * values[s] for w, values in dimensions.items())
                    for s in range(len(totals))]
        if actual != expected:
            raise ArithmeticError(f"The independent ordinary cochain counts differ at {weight}")
    result = dict(group="Sp3", level=level, columns=columns, nonempty=nonempty, spin_dimensions=totals,
                  checked_boundary_coordinates=entries)
    record("spectrum.json", result)
    if len(archive.namelist()) != len(names) or set(archive.namelist()) != names:
        raise ValueError("Unexpected or missing certificate members")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--libraries", required=True, type=Path)
    p.add_argument("--level", type=int, choices=(18,22,26), required=True)
    p.add_argument("--scratch", type=Path, help="Keep resumable native source and minor checkpoints")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    dest = a.out or a.verify
    if a.out:
        if a.scratch:
            a.scratch.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=dest.parent) as folder:
            stage = Path(folder) / dest.name
            with ZipFile(stage, "w") as archive:
                result = calculate(a.repository.resolve(), a.libraries.resolve(), a.level, archive, True, a.scratch)
            with ZipFile(stage) as archive:
                if archive.testzip() or archive.read("spectrum.json") != encoded(result):
                    raise ArithmeticError("The written spectrum differs")
            dest.hardlink_to(stage)
    else:
        with ZipFile(dest) as archive:
            result = calculate(a.repository.resolve(), a.libraries.resolve(), a.level, archive, False)
    print(result["level"], result["nonempty"], result["spin_dimensions"], result["checked_boundary_coordinates"])
