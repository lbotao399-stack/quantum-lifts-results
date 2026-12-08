"""Certify the two parity ranks into the twelve-letter rectangle by direct integral trace coefficients."""
import argparse
import json
from pathlib import Path

from degree_ten_census import digest, read
from nine_letter_rank_maps import finite_map, groups, image_basis


def calculate(repository, data):
    scan = data / "su4-pure-dotted-index-scan.json"
    records = {tuple(r["dotted"]): r["length_dimensions"] for r in read(scan)["charges"]}
    dims = [a - b for a, b in zip(records[6, 6][12], records[7, 5][12], strict=True)]
    result = []
    for parity, target, stable in zip((-1, 1), dims[:2], dims[2:], strict=True):
        # At stable maximal length the only class here is the sixth power
        # of the two-letter trace, in positive parity.
        rank = stable - int(parity == 1)
        checks = []
        for prime, independent in ((1000003, False), (1000033, True)):
            images, trials = image_basis(repository, 11, (6, 6), rank, prime, independent, parity)
            framed = groups(images)
            if len(framed) != 1 or [l[:2] for l in framed[0][0]] != [(0, 1)] * 6 + [(1, 0)] * 6:
                raise ArithmeticError("Unexpected content at maximal length")
            witness = finite_map(4, framed, target, prime, False, None)
            if witness["rank"] != target:
                raise ArithmeticError(("The incoming minor does not span the target", parity, prime))
            checks.append(dict(prime=prime, independent_splitting=independent, trials=trials, minor=witness))
        result.append(dict(parity=parity, target=target, stable_image_rank=rank, checks=checks))
    return dict(scan_sha256=digest(scan), source_length=11, target_length=12, colours=4, maps=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The terminal rank certificates differ")
