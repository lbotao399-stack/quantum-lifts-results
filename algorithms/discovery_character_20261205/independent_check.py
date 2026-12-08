#!/usr/bin/env python3
"""Rebuild the complete screen using literal rim strips and ordered contents.

The production character, canonical-weight reduction and histogram routines
are not imported. The independent character module enumerates actual boxes
of Young diagrams, whereas the constructor uses beta-number bead moves.
"""
from collections import Counter
from functools import cache
import argparse
import hashlib
import importlib.util
from itertools import permutations, product
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHARACTERS = ROOT/"algorithms/symplectic_independent_20261204/characters.py"
spec = importlib.util.spec_from_file_location("literal_rim_strip_characters", CHARACTERS)
characters = importlib.util.module_from_spec(spec)
spec.loader.exec_module(characters)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@cache
def patterns(weight, length):
    """Literal ordered species counts, with no coordinate permutation quotient."""
    if min(weight) < 0 or length < 0 or length > sum(weight):
        return ()
    degree_bound = sum(weight)-length+1
    alphabet = []
    for a, b in product(range(weight[0]+1), range(weight[1]+1)):
        for mask in range(8):
            bits = tuple((mask >> i) & 1 for i in range(3))
            charge = (a, b)+bits
            if 1 <= sum(charge) <= degree_bound and all(v <= w for v, w in zip(charge, weight)):
                alphabet.append((charge, (1+sum(bits)) % 2))
    alphabet.sort(reverse=True)
    counts = Counter()

    def visit(start, remaining, left, chosen):
        if not left:
            if not any(remaining):
                bosons = tuple(sorted((n for odd, n in chosen if not odd), reverse=True))
                fermions = tuple(sorted((n for odd, n in chosen if odd), reverse=True))
                counts[bosons, fermions] += 1
            return
        for index in range(start, len(alphabet)):
            charge, odd = alphabet[index]
            bound = left
            for a, b in zip(remaining, charge):
                if b:
                    bound = min(bound, a//b)
            following = remaining
            for number in range(1, bound+1):
                following = tuple(a-b for a, b in zip(following, charge))
                if sum(following) >= left-number:
                    visit(index+1, following, left-number, chosen+((odd, number),))

    visit(0, weight, length, ())
    return tuple((bosons, fermions, count) for (bosons, fermions), count in counts.items())


@cache
def highest_dimension(rank, weight, length):
    answer = Counter()
    rho = (2, 1, 0)
    for odd_reflection in (False, True):
        for order in permutations(range(3)):
            inversion_count = sum(order[i] > order[j] for i in range(3) for j in range(i+1, 3))
            sign = (-1)**(inversion_count+odd_reflection)
            shifted = (weight[0]+odd_reflection, weight[1]-odd_reflection) + tuple(
                weight[i+2]+rho[i]-rho[order[i]] for i in range(3))
            for bosons, fermions, count in patterns(shifted, length):
                answer[sum(fermions)] += sign*count*characters.gauge_multiplicity(bosons, fermions, rank)
    assert all(value >= 0 for value in answer.values())
    return {str(k): v for k, v in sorted(answer.items()) if v}


def run(report_path, out):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    report = json.loads(report_path.read_text())
    registration = json.loads((HERE/"REGISTER.json").read_text())
    assert report["status"] == "complete_exact_character_screen"
    for path, sha in report["source_pins"].items():
        assert digest(ROOT/path) == sha, (path, "source pin mismatch")
    frozen = {str(path.relative_to(ROOT)): digest(path) for path in
              (HERE/"independent_check.py", CHARACTERS, HERE/"REGISTER.json", report_path)}
    expected = {(rank, tuple(dotted)+(a, b, total-a-b))
                for rank in registration["ranks"] for dotted in registration["dotted_weights"]
                for total in registration["flavour_totals"] for a in range(total+1)
                for b in range(total-a+1) if a >= b >= total-a-b >= 0}
    actual = {(row["rank"], tuple(row["native_weight"])) for row in report["rows"]}
    assert expected == actual and len(actual) == len(report["rows"])
    controls = characters.low_degree_controls()
    checked_dimensions = checked_blocks = 0
    completed = []
    for row in report["rows"]:
        rank, weight = row["rank"], tuple(row["native_weight"])
        assert [c["length"] for c in row["cochains"]] == list(range(sum(weight)+2))
        assert [b["length"] for b in row["blocks"]] == list(range(sum(weight)+1))
        for cochain in row["cochains"]:
            length = cochain["length"]
            finite = highest_dimension(rank, weight, length)
            stable = highest_dimension(max(1, length), weight, length)
            assert finite == cochain["finite_by_fermion_degree"]
            assert stable == cochain["stable_by_fermion_degree"]
            relation = {str(degree): stable.get(str(degree), 0)-finite.get(str(degree), 0)
                        for degree in set(map(int, stable)) | set(map(int, finite))}
            assert all(value >= 0 for value in relation.values())
            relation = {key: value for key, value in relation.items() if value}
            assert relation == cochain["relation_by_fermion_degree"]
            assert sum(finite.values()) == cochain["finite_dimension"]
            assert sum(stable.values()) == cochain["stable_dimension"]
            assert sum(relation.values()) == cochain["relation_dimension"]
            checked_dimensions += 2
        for block in row["blocks"]:
            length = block["length"]
            source, outgoing = row["cochains"][length:length+2]
            upper = min(source["finite_dimension"], outgoing["relation_dimension"])
            assert block["fortuitous_dimension_interval"] == [0, upper]
            assert block["status"] == ("exact_no_fortuity" if upper == 0 else "unresolved_requires_differentials")
            checked_blocks += 1
        completed.append(dict(rank=rank, weight=list(weight), dimensions_checked=checked_dimensions,
                              blocks_checked=checked_blocks))
        print(json.dumps(completed[-1]), flush=True)
        out.with_name(out.stem+".partial.json").write_text(json.dumps(dict(
            status="partial", source_pins=frozen, completed=completed), indent=2)+"\n")
    assert checked_blocks == report["blocks"] == 344
    for path, sha in frozen.items():
        assert digest(ROOT/path) == sha
    result = dict(status="passed", complete_window_verified=True, columns=len(completed),
                  independent_character_algorithm="Literal connected skew rim strips with no 2x2 square; not bead moves.",
                  independent_pattern_algorithm="Literal ordered species recursion without coordinate symmetry quotient.",
                  symmetric_character_controls=controls, dimension_maps_checked=checked_dimensions,
                  quotient_bounds_checked=checked_blocks, source_pins=frozen,
                  wall_ns=time.monotonic_ns()-start_wall, processor_ns=time.process_time_ns()-start_cpu,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  positive_discoveries_claimed=0, differential_matrices_computed=0,
                  scope="All exact character dimensions and derived bounds are independently reconstructed; proof of the connecting-map bound is in PROOF.md.")
    out.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, default=HERE/"screen.json")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.report, args.out)
