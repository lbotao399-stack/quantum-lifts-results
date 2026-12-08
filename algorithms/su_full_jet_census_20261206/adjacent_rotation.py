"""Certify consecutive Q0 ranks with two resident length frames and a second-prime replay."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZipFile

from low_levels import save
from orbit_level import dimensions
from review_rotation_minors import checked_minor, highest_dimensions
from rotation_minors import native_inputs, seed_for


def native_record(directory, member, command, env=None):
    if directory is None:
        return json.loads(subprocess.check_output(command, env=env))
    path = directory/member
    if path.is_file():
        return json.loads(path.read_bytes())
    raw = subprocess.check_output(command, env=env)
    record = json.loads(raw)
    with NamedTemporaryFile(dir=directory, delete=False) as temp:
        temp.write(raw)
    Path(temp.name).replace(path)
    return record


def calculate(repository, data, colours, weight, output, scratch=None, stream_review=False,
              edge_minors=False, sparse_minors=False, stream_minors=False, compact_review_from=None):
    root, pins = native_inputs(repository)
    degree = sum(weight)
    level = 2*degree + sum(weight[:2])
    table = dimensions(data, colours, level)
    if (weight not in table or weight[0] < weight[1] or weight[2] < weight[3] or weight[3] < weight[4]):
        raise ValueError("Expected a registered dominant charge in dotted-first order")
    dims = highest_dimensions(table, weight)
    native = (*weight[2:], *weight[:2])
    tag = "-".join(map(str, weight))
    gauge = f"SU{colours}"
    prime, other = 1000003, 1000033
    seed = seed_for(colours, prime, tag+"/adjacent")
    second = seed_for(colours, other, tag+"/chain")
    source = Path(__file__).with_suffix(".cpp")
    source_hashes = {**pins, source.name:sha256(source.read_bytes()).hexdigest()}
    directory = None
    if scratch is not None:
        key = sha256(json.dumps([gauge, weight, prime, other, seed, second, source_hashes],
                                sort_keys=True).encode()).hexdigest()
        directory = scratch/key
        directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as build:
        binary = Path(build)/"adjacent"
        first_sources = [source]
        if stream_minors:
            first_sources = [source.with_name("streamed_adjacent_edge.cpp")]
        elif sparse_minors:
            first_sources = [source.with_name(k) for k in ("sparse_adjacent_edge.cpp", "sparse_minor.cpp")]
        elif edge_minors:
            first_sources = [source.with_name("adjacent_edge_minor.cpp")]
        subprocess.run(["c++", "-std=c++17", "-O3", "-I", str(root/"native"),
                        "-I", str(root), *map(str, first_sources), "-o", str(binary)], check=True)
        if first_sources != [source]:
            hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in first_sources}
            first_hash = "-".join(hashes.values())
            edges = []
            for y in range(1, degree+1):
                trial = seed_for(colours, prime, tag+f"/minor/{y}")
                args = [str(binary), gauge, *map(str, native), str(y), str(prime), str(trial)]
                edge = native_record(directory, f"minor-{y}-{first_hash}.json", args)
                if (edge["mode"] != "adjacent_edge_minor" or edge["gauge"] != gauge
                        or edge["sector"] != list(native) or edge["seed"] != trial or edge["prime"] != prime
                        or (edge["j"], edge["length"]) != (level, y)):
                    raise ValueError("The independently framed minor belongs to another edge")
                edges.append({k: edge[k] for k in ("length", "seed", "source", "target", "minor")})
                print(weight, "minor", y, edge["minor"]["rank"], flush=True)
            first = dict(mode="adjacent_rotation_minors", gauge=gauge, sector=list(native), j=level, prime=prime,
                         seed=seed, edge_source_sha256=hashes, edges=edges)
        else:
            first = native_record(directory, "minors.json", [str(binary), gauge, *map(str, native), str(prime), str(seed)])
        if (first["mode"] != "adjacent_rotation_minors" or first["gauge"] != gauge
                or first["sector"] != list(native) or first["prime"] != prime
                or first["seed"] != seed or first["j"] != level
                or [e["length"] for e in first["edges"]] != list(range(1, degree+1))):
            raise ValueError("The adjacent minors have a different scope")
        ranks = [0]
        for edge in first["edges"]:
            y = edge["length"]
            if (edge["source"], edge["target"]) != (dims[y], dims[y+1]):
                raise ArithmeticError("The native frames differ from the independent Weyl character")
            ranks.append(checked_minor(edge["minor"], dims[y+1], dims[y], prime))

        env = {**os.environ, "A_MARGIN": "3", "A_CHECK": "1", "A_SCALAR": "0", "A_VERB": "0",
               "A_NORHO": "1", "PAR_THREADS": "1"}
        reviewed = []
        # The independent builder regenerates its own frames and rank elimination.
        # Bound the saved frames, including the two neighbouring lengths at each cut.
        chain_end = min(6, degree) if stream_review else degree
        if sparse_minors or stream_minors:
            chain_end = 0
        if compact_review_from is not None and not chain_end < compact_review_from <= degree:
            raise ValueError("The compact review must start within the second-prime edge interval")
        if chain_end:
            chain = Path(build)/"chain"
            subprocess.run(["c++", "-std=c++17", "-O3", str(root/"native/engine.cpp"), "-o", str(chain)], check=True)
        for start in range(1, chain_end+1, 3):
            stop = min(start+2, chain_end)
            args = [str(chain), "chain", gauge, *map(str, native), str(start), str(stop), str(second), str(other)]
            result = native_record(directory, f"lengths-{start}-{stop}.json", args, env)
            if (result["mode"] != "chain" or result["gauge"] != gauge or result["sector"] != list(native)
                    or (result["j"], result["seed"], result["prime"]) != (level, second, other)
                    or [b["Y"] for b in result["blocks"]] != list(range(start, stop+1))):
                raise ValueError("The second-prime calculation covers another length interval")
            for block in result["blocks"]:
                y = block["Y"]
                upper = dims[y]-ranks[y-1]-ranks[y]
                if upper < 0 or (block["dim"], block["rank_in"], block["rank_out"], block["h"]) != (
                        dims[y], ranks[y-1], ranks[y], upper):
                    raise ArithmeticError(("Adjacent ranks disagree", weight, y))
                reviewed.append(dict(length=y, dimension=dims[y], incoming=ranks[y-1], outgoing=ranks[y],
                                     cohomology_upper=upper))
        replay_sources = {}
        if chain_end < degree:
            binaries = {}
            for y in range(chain_end+1, degree+1):
                name = ("compact_adjacent_review.cpp" if compact_review_from is not None and y >= compact_review_from
                        else "review_adjacent_edge.cpp")
                if name not in binaries:
                    edge_source = Path(__file__).with_name(name)
                    replay_sources[name] = sha256(edge_source.read_bytes()).hexdigest()
                    binaries[name] = Path(build)/edge_source.stem
                    subprocess.run(["c++", "-std=c++17", "-O3", "-I", str(root/"native"),
                                    str(edge_source), "-o", str(binaries[name])], check=True)
                edge_seed = seed_for(colours, other, tag+f"/edge/{y}")
                args = [str(binaries[name]), gauge, *map(str, native), str(y), str(other), str(edge_seed)]
                edge = native_record(directory, f"edge-{y}-{replay_sources[name]}.json", args)
                if (edge["mode"] != "rotation_edge_rank" or edge["gauge"] != gauge
                        or edge["sector"] != list(native) or edge["prime"] != other or edge["seed"] != edge_seed
                        or (edge["j"], edge["length"], edge["source"], edge["target"], edge["rank"]) !=
                           (level, y, dims[y], dims[y+1], ranks[y])):
                    raise ArithmeticError(("Independent streamed edge disagrees", weight, y))
                upper = dims[y]-ranks[y-1]-ranks[y]
                if upper < 0:
                    raise ArithmeticError(("Adjacent ranks exceed the dimension", weight, y))
                reviewed.append(dict(length=y, dimension=dims[y], incoming=ranks[y-1], outgoing=ranks[y],
                                     cohomology_upper=upper))
                print(weight, "verified edge", y, ranks[y], flush=True)
    metadata = dict(colours=colours, weight=weight, level=level, prime=prime, check_prime=other, check_seed=second,
                    source_sha256=source_hashes,
                    character_sha256=sha256((data/f"su{colours}-cochains.csv.gz").read_bytes()).hexdigest(),
                    lengths=reviewed)
    if replay_sources:
        metadata["edge_review"] = dict(after_length=chain_end, source_sha256=replay_sources)
        if compact_review_from is not None:
            metadata["edge_review"]["compact_from"] = compact_review_from
    temporary = output.with_suffix(".writing")
    with ZipFile(temporary, "w") as z:
        save(z, "minors.json", first)
        save(z, "review.json", metadata)
    temporary.replace(output)
    print(weight, sum(r["cohomology_upper"] for r in reviewed), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--colours", type=int, choices=(3, 4), required=True)
    p.add_argument("--weight", type=int, nargs=5, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--scratch", type=Path, help="Retain completed native packets between runs")
    p.add_argument("--stream-review", action="store_true",
                   help="Check edges above length six one target skeleton at a time")
    p.add_argument("--compact-review-from", type=int, metavar="LENGTH",
                   help="Batch the certified target frame and use compact reverse-column pivots from this length")
    framing = p.add_mutually_exclusive_group()
    framing.add_argument("--edge-minors", action="store_true",
                         help="Build and checkpoint the first-prime minors in separate length frames")
    framing.add_argument("--sparse-minors", action="store_true",
                         help="Evaluate batches of target functionals and check every edge on a fresh full frame")
    framing.add_argument("--stream-minors", action="store_true",
                         help="Eliminate each target batch immediately and check each rank on a fresh full frame")
    args = p.parse_args()
    calculate(args.repository.resolve(), args.data, args.colours, tuple(args.weight), args.out, args.scratch,
              args.stream_review, args.edge_minors, args.sparse_minors, args.stream_minors, args.compact_review_from)
