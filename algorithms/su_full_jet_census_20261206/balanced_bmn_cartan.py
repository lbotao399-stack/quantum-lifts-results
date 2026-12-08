"""Verify the balanced degree-eleven Cartan minor and transport its derivative-free summands."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns, weight_multiplicity
from bmn_taylor_descendants import projected_multiplicity
from frontier import CUTOFFS, blocks
from low_levels import native
from orbit_level import dimensions
from review_cartan_level_span import check_column
from review_orbit_level import THEOREM_SHA256
from schur_characters import branching, transpose


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(repository, data, n, source, parents, parent_receipt, certificate):
    native(repository)
    w = (0, 0, 4, 4, 3)
    record = json.loads(certificate.read_bytes())
    parent = json.loads(parent_receipt.read_bytes())
    character_file = data / f"su{n}-cochains.csv.gz"
    theorem = repository / "algorithms/perturbative_cartan_targets.md"
    earlier = json.loads((data / f"su{n}-level18-parents-review.json").read_bytes())
    if (digest(theorem) != THEOREM_SHA256 or record["colours"] != n or tuple(record["weight"]) != w
            or (parent["colours"], parent["through"], parent["representative_sha256"]) != (n, 19, digest(parents))
            or parent["previous_sha256"] != earlier["representative_sha256"]
            or parent["factors_sha256"] != digest(data / f"su{n}-through16.zip")
            or parent["span_sha256"] != digest(data / f"su{n}-level19-span.zip")
            or parent["review_sha256"] != digest(data / f"su{n}-level19-span-review.json")
            or record["inputs"] != dict(base_sha256=parent["representative_sha256"],
                                        character_sha256=digest(character_file))):
        raise ValueError("Mismatched native parents, charge, Cartan theorem or character")
    cochains = dimensions(data, n, 22)[w]
    with ZipFile(parents) as archive:
        checked = check_column(archive, n, w, cochains, record)
    by_length = {}
    for row in record["nonzero_sectors"]:
        y = row["length"]
        if (y in by_length or row["parity"] != (-1)**y or row["dimension"] != row["products"]
                or row["translations"] != 0 or row["intersection"] != 0):
            raise ArithmeticError("Incorrect parity or dressing of a derivative-free class")
        by_length[y] = row

    highest = {v: rows for v, rows in highest_columns(source, n).items() if sum(v) == 11}
    strips = branching(w)
    if set(strips) != {transpose(v) for v in highest}:
        raise ArithmeticError("The balanced charge does not see every derivative-free diagram")
    sector = []
    for spin in range(12):
        y = 11 - spin
        counts = [0] * 6
        for v, rows in highest.items():
            multiplicity = weight_multiplicity(v, w[2:])
            shape = transpose(v)
            if multiplicity != flavour_character(v)[w[2:]] or multiplicity != strips[shape]:
                raise ArithmeticError("The three weight multiplicities differ")
            if spin < len(rows):
                for i, value in enumerate(rows[spin]):
                    counts[i] += multiplicity * value
        size, outgoing, incoming, joint, h, gravitons = counts
        row = by_length.get(y, {})
        if (size != cochains[y, -1][1] + cochains[y, 1][1] or size - outgoing - incoming != h
                or joint - incoming != h or gravitons != h or row.get("products", 0) != h):
            raise ArithmeticError(("Cartan rank and the two native boundary ranks differ", n, y, counts))
        sector.append(dict(length=y, cochains=size, outgoing=outgoing, incoming=incoming, cohomology=h,
                           cartan_rank=h, determinant=row.get("determinant", 1)))
    if sum(r["cohomology"] for r in sector) != checked["dimension"]:
        raise ArithmeticError("The independently reconstructed native products do not exhaust the charge")

    old_bmn = data / f"su{n}-bmn-taylor.json"
    old_hooks = data / f"su{n}-taylor-hooks.json"
    bmn, hooks = (json.loads(path.read_bytes()) for path in (old_bmn, old_hooks))
    bmn_source = data / f"su{n}-bmn-sources.json"
    shear = repository / "algorithms/su3_j30_classical_ranks/bmn_return/README.md"
    if (bmn["colours"] != n or bmn["bmn_sha256"] != digest(bmn_source)
            or bmn["forward_shear_proof_sha256"] != digest(shear) or hooks["theorem_sha256"] != THEOREM_SHA256
            or hooks["upstream_git_blob"] != SOURCE_BLOBS[n]
            or any(digest(data / name) != pin for name, pin in hooks["input_sha256"].items())):
        raise ValueError("The prior closure or Cartan certificate changed")
    charges = sorted({r[2:7] for r in blocks(n, CUTOFFS[n]) if sum(r[2:7]) == 11})
    by_level = Counter()
    for charge in charges:
        level = 22 + sum(charge[:2])
        for v, rows in highest.items():
            shape = transpose(v)
            multiplicity = projected_multiplicity(v, charge)
            if multiplicity != branching(charge).get(shape, 0):
                raise ArithmeticError("Ordinary-weight strip removal and strip addition disagree")
            by_level[level] += multiplicity * sum(row[4] for row in rows)
    narrow = sum(by_level.values())
    if narrow != bmn["by_degree"]["11"]["closed"] or by_level[22] != bmn["by_degree"]["11"]["derivative_free"]:
        raise ArithmeticError("The previously computed closed source spectrum differs")
    wide = hooks["by_degree"]["11"]["classes"]
    previous = hooks["incoming_bounds"]["11"]
    prior = (previous["previous_bmn_lower"] + previous["maximal_classes"] - previous["previous_maximal_lower"]
             + previous["additional_bmn_lower"] + wide)
    if narrow + wide < prior:
        raise ArithmeticError("The new degree-eleven count is below the previous bound")
    return dict(colours=n, level=22, charge=w, input_sha256={
                    "parents": digest(parents), "parent_receipt": digest(parent_receipt), "balanced_minors": digest(certificate),
                    character_file.name: digest(character_file), old_bmn.name: digest(old_bmn), old_hooks.name: digest(old_hooks)},
                upstream_git_blob=SOURCE_BLOBS[n], cartan_theorem_sha256=THEOREM_SHA256,
                native=sector, classical_at_charge=checked["dimension"], diagrams=len(highest),
                registered_degree_eleven_charges=len(charges), narrow_by_level=dict(sorted(by_level.items())),
                narrow_permanent=narrow, wider_hook_permanent=wide, degree_eleven_permanent_lower=narrow+wide,
                previous_degree_eleven_lower=prior, increase_over_hook_bound=narrow+wide-prior)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours", type=int, choices=(3, 4), required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    for name in ("repository", "source", "parents", "parent-receipt", "certificate"):
        parser.add_argument("--" + name, required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = verify(args.repository.resolve(), args.data.resolve(), args.colours, args.source,
                    args.parents, args.parent_receipt, args.certificate)
    encoded = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The balanced charge certificate differs")
    print(args.colours, result["classical_at_charge"], result["degree_eleven_permanent_lower"],
          result["increase_over_hook_bound"])
