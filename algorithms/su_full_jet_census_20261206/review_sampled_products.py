"""Rebuild sampled product minors from independent sorted trace monomials."""
import argparse
import json
from pathlib import Path

from degree_ten_census import digest, read
from level25_complete import balanced_basis
from low_levels import native
from orbit_level import dimensions
from schur_survivors import parity_index


def review(repository, data, base, packet):
    native(repository)
    cert = read(packet)
    n, level, w = cert["colours"], cert["level"], tuple(cert["weight"])
    if len(w) != 5 or min(w) < 0 or level != 2*sum(w) + sum(w[:2]):
        raise ValueError("Invalid native weight or level")
    parents = read(data / f"su{n}-level{level-3}-parents-review.json")
    pins = dict(base_sha256=digest(base), character_sha256=digest(data / f"su{n}-cochains.csv.gz"))
    if (parents["colours"] != n or parents["through"] != level-3
            or parents["representative_sha256"] != pins["base_sha256"] or cert["inputs"] != pins):
        raise ValueError("The parent representatives or finite-colour dimensions differ")
    dy = dimensions(data, n, level)[w]
    rows = balanced_basis(base, w, cert, dy)
    ranks = [sum(row["products"] for row in rows if row["parity"] == p) for p in (-1, 1)]
    if cert["products_lower"] != ranks or cert["signed_indices"] != parity_index(dy, sum(w)):
        raise ArithmeticError("The stated product ranks or native Euler indices differ")
    return dict(colours=n, level=level, weight=w, packet_sha256=digest(packet),
                inputs=pins, lengths=rows, products_lower=ranks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--packet", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = review(args.repository.resolve(), args.data, args.base, args.packet)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent product replay differs")
    print(result["products_lower"])
