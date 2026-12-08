"""Independently project the transpose of the native Lie bracket on all five-scalar colour weights."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from struct import unpack_from
import subprocess

from seventh_spectators import native_paths


def calculate(repository, producer, ranker, destination):
    page = native_paths(repository)
    colour = json.loads(gzip.decompress((page / "inputs.json.gz").read_bytes()))
    weights = [[0]*4 for _ in range(52)]
    constants = []
    for i, j, terms in colour["brackets"]:
        for h, c in terms:
            constants.append((i, j, h, int(c)))
            if i < 4 and j == h:
                weights[j][i] = int(c)
    lines = [*weights, (len(constants),), *constants]
    fields = "".join(" ".join(map(str, row))+"\n" for row in lines).encode()
    orbits = json.loads((page / "mixed_221.json").read_bytes())["blocks"]
    results = []
    for orbit in orbits:
        weight = orbit["weight"]
        prefix = (" ".join(map(str, weight))+"\n").encode()
        native = subprocess.check_output([producer], input=prefix+fields)
        height, width = unpack_from("<II", native)
        rank = int(subprocess.check_output([ranker], input=native))
        results.append(dict(weight=weight, orbit=orbit["orbit"], rows=height, columns=width,
                            integral_image_rank_lower=rank))
        print(weight, height, width, rank, flush=True)
    packet = {"prime": 1000003, "integral_brackets_sha256": sha256(fields).hexdigest(), "blocks": results}
    destination.write_text(json.dumps(packet,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "producer", "ranker", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    calculate(args.repository.resolve(), args.producer.resolve(), args.ranker.resolve(), args.out)
