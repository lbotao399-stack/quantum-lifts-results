"""Recover the two independent sets of native correction coordinates from the frozen SU(3) stages."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import struct
import subprocess
from zipfile import ZipFile


PIN = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
DATA = "data/N4_SU3_j30_"
CLASSICAL = "algorithms/su3_j30_classical_ranks/"
HERE = Path(__file__).resolve().parent


def pinned(repository, name):
    return subprocess.check_output(["git", "-C", str(repository), "show", f"{PIN}:{name}"])


def stage_pivots(archive, family, expected_count, dimension):
    names = sorted(n for n in archive.namelist() if n.startswith(family + "/"))
    if len(names) != expected_count:
        raise ValueError(f"Incomplete {family} stages")
    pivots = set()
    for name in names:
        record = json.loads(archive.read(name))
        new = set(record["pivots"])
        if (not record.get("consistent", True) or len(new) != record["rank"]
                or len(new) != len(record["pivots"]) or pivots & new
                or any(i < 0 or i >= dimension for i in new)):
            raise ValueError(f"Invalid pivots in {name}")
        pivots.update(new)
    return pivots


def indices_hash(indices):
    return sha256(b"".join(struct.pack("<I", i) for i in sorted(indices))).hexdigest()


def minor_rank(entry):
    data = entry["data"]
    raw = (json.dumps(data, separators=(",", ":")) + "\n").encode()
    minor = data["minor"]
    if (sha256(raw).hexdigest() != entry["sha256"] or not 0 < minor["det"] < data["prime"]
            or data["sector"] != [6, 3, 3, 1, 1] or data["mode"] != "C_odd_projected_classical_image"):
        raise ValueError("The adjacent rational rank witness changed")
    for indices, limit in ((minor["rows"], data["odd_target"]), (minor["columns"], data["odd_source"])):
        if len(indices) != len(set(indices)) or len(indices) != minor["rank"] or any(i < 0 or i >= limit for i in indices):
            raise ValueError("Invalid native minor coordinates")
    return minor["rank"]


def rank_profile(repository, export=None):
    source = json.loads(pinned(repository, DATA + "source_order_20261119.json"))
    dimensions = source["block_sizes"]
    if dimensions != [28311, 49328] or source["counts"] != [17, 57]:
        raise ValueError("The native source profiles changed")
    total = sum(dimensions)
    with ZipFile(BytesIO(pinned(repository, DATA + "original_stages_p1000033.zip"))) as archive:
        first = stage_pivots(archive, "first", 13, dimensions[0])
        incoming = stage_pivots(archive, "incoming", 37, dimensions[1])
        coupled_second = stage_pivots(archive, "second", 37, total)
    if first & coupled_second:
        raise ValueError("The joint elimination reused first-stage pivots")
    coupled = first | coupled_second
    separate = first | {dimensions[0] + i for i in incoming}
    minors = json.loads(gzip.decompress(pinned(repository, CLASSICAL + "instanton_probe/outgoing_minors.json.gz")))
    first_in = minors["n4r7oddin-final"]
    first_out = minors["n4r7oddout-final"]
    if not (first_in["data"]["length"] == 9 and first_out["data"]["length"] == 10
            and minor_rank(first_in) == len(first)
            and len(first) + minor_rank(first_out) == first_in["data"]["odd_target"] == first_out["data"]["odd_source"]):
        raise ArithmeticError("The adjacent first-correction maps did not saturate the middle dimension")
    joint = json.loads(pinned(repository, DATA + "joint_rank_20261119.json"))
    stacked = sum(record["rank_increment"] for record in joint["stages"])
    returned = json.loads(pinned(repository, CLASSICAL + "bmn_return/product.json"))
    witnesses = json.loads(gzip.decompress(pinned(repository, CLASSICAL + "bmn_return/native-minors.json.gz")))
    determinants = [witnesses["products"][str(p)]["augmented"]["det"] for p in (1000003, 1000033)]
    if (returned["return_coefficient"] != 240 or returned["terms_after_substitutions"][-1] != returned["bmn_terms"]
            or determinants != [563838, 242547] or stacked != joint["joint_measured_rank"]
            or len(incoming) + stacked + 1 != joint["source_dimension"]):
        raise ArithmeticError("The returned class did not saturate the kernel of Cartan restriction")
    ward = json.loads(pinned(repository, CLASSICAL + "bmn_return/reverse_ward_a8.json"))[0]["result"]
    if ([(row["spin"], row["flavour"]) for row in ward] != [(0, 1), (0, 2), (1, 1), (1, 2)]
            or any(row["equations"] != sum(row["by_input_colour"]) for row in ward)):
        raise ArithmeticError("Incomplete reverse Taylor Ward certificate")
    packet = json.loads(pinned(repository, "algorithms/su3_independent_prime_20261118/quantum_source/result.json"))
    if packet["source_sha256"] != "103c9e6ffec0fc8bb6a0da4e02594d58c5e701f552a8baf7f24fc5a155427472":
        raise ValueError("Unexpected R-007 representative")
    if len(coupled) != len(separate):
        raise ArithmeticError("The two production pivot bases have different dimensions")
    free_first = set(range(dimensions[0])) - first
    free_second = set(range(dimensions[1])) - incoming
    if export:
        axes = {"first_pivots": sorted(first), "first_free": sorted(free_first),
                "second_pivots": sorted(incoming), "second_free": sorted(free_second)}
        export.write_text(json.dumps(axes, separators=(",", ":")) + "\n")
    return {
        "source_commit": PIN, "source_sha256": packet["source_sha256"],
        "native_coordinates": dimensions, "first_Q0_rank": len(first), "second_Q0_rank": len(incoming),
        "second_outgoing_and_Cartan_rank": stacked, "second_Cartan_kernel_on_cohomology": 1,
        "BMN_augmented_determinants": determinants, "reverse_Taylor_coefficient": returned["return_coefficient"],
        "Ward_equations": sum(row["equations"] for row in ward),
        "joint_rank_over_Q": len(separate), "affine_dimension_over_Q": total - len(separate),
        "first_free": len(free_first), "second_free_at_fixed_first": len(free_second),
        "baseline_pivot_intersection": len(separate & coupled),
        "baseline_joint_free_by_order": [sum(i not in coupled for i in range(dimensions[0])),
                                        sum(i not in coupled for i in range(dimensions[0], total))],
        "split_first_pivot_sha256": indices_hash(first), "split_second_pivot_sha256": indices_hash(incoming),
        "split_first_free_sha256": indices_hash(free_first), "split_second_free_sha256": indices_hash(free_second),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=HERE)
    parser.add_argument("--export-indices", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = rank_profile(args.repository, args.export_indices)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.write:
        args.write.write_text(encoded)
    elif result != json.loads((HERE / "result.json").read_bytes()):
        raise ArithmeticError("The published rank profile changed")
    print(encoded, end="")
