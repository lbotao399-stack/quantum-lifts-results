#!/usr/bin/env python3
"""Exact full-jet relation screen for Sp(N), without trace-word enumeration.

Character dimensions bound the *fortuitous quotient*, not ordinary cohomology.
The alphabet and Weyl differences are the repository's native conventions.
"""
from __future__ import annotations

import argparse
from collections import Counter
from functools import cache
import hashlib
from itertools import permutations, product
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNTIME = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
sys.path.insert(0, str(RUNTIME))
from sp_dimensions import multiplicity_parts


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dominant_triples(total):
    return tuple((a, b, total-a-b) for a in range(total, -1, -1)
                 for b in range(min(a, total-a), -1, -1)
                 if 0 <= total-a-b <= b)


def canonical_weight(weight):
    """Permutation of the two even and three odd coordinates is invertible."""
    return tuple(sorted(weight[:2], reverse=True) + sorted(weight[2:], reverse=True))


def content_patterns(weight, length):
    if len(weight) != 5 or min(weight) < 0 or length < 0 or sum(weight) < length:
        return ()
    return _content_patterns(canonical_weight(tuple(weight)), length)


@cache
def _content_patterns(weight, length):
    """Collect species multiplicities; never construct a trace word or matrix.

    The recursion is over nonzero species multiplicities. Charge permutations
    are quotiented *only* in this dimension calculation, never on operators.
    """
    maximum = sum(weight)-length+1
    alphabet = []
    for a, b in product(range(weight[0]+1), range(weight[1]+1)):
        for bits in product((0, 1), repeat=3):
            charge = (a, b)+bits
            if 1 <= sum(charge) <= maximum and all(x <= y for x, y in zip(charge, weight)):
                alphabet.append((charge, (1+sum(bits)) % 2))
    alphabet.sort(reverse=True)
    counts = Counter()

    def visit(start, remaining, left, bosons, fermions):
        if not left:
            if not any(remaining):
                counts[tuple(sorted(bosons, reverse=True)), tuple(sorted(fermions, reverse=True))] += 1
            return
        if sum(remaining) < left:
            return
        for index in range(start, len(alphabet)):
            charge, odd = alphabet[index]
            bound = min([left]+[r//v for r, v in zip(remaining, charge) if v])
            for count in range(1, bound+1):
                following = tuple(r-count*v for r, v in zip(remaining, charge))
                visit(index+1, following, left-count,
                      bosons+(() if odd else (count,)), fermions+((count,) if odd else ()))

    visit(0, weight, length, (), ())
    return tuple((bosons, fermions, count) for (bosons, fermions), count in sorted(counts.items()))


@cache
def highest_patterns(weight, length):
    """Apply all even-group Weyl differences before any gauge character call."""
    answer = Counter()
    for shift, dotted_sign in ((0, 1), (1, -1)):
        for order in permutations(range(3)):
            sign = dotted_sign * (-1)**sum(order[i] > order[j] for i in range(3) for j in range(i+1, 3))
            shifted = (weight[0]+shift, weight[1]-shift) + tuple(
                weight[i+2]+order[i]-i for i in range(3))
            for bosons, fermions, count in content_patterns(shifted, length):
                answer[bosons, fermions] += sign*count
    return tuple((bosons, fermions, count) for (bosons, fermions), count in sorted(answer.items()) if count)


@cache
def dimensions(rank, weight, length):
    if rank < 1:
        raise ValueError("The mathematical character routine requires positive rank.")
    values = Counter()
    for bosons, fermions, count in highest_patterns(weight, length):
        values[sum(fermions)] += count*multiplicity_parts(bosons, fermions, rank)
    assert all(value >= 0 for value in values.values()), (rank, weight, length, values)
    return {str(degree): value for degree, value in sorted(values.items()) if value}


def screen_weight(rank, weight):
    """All lengths of one highest-weight complex, including the zero termini."""
    if rank < 3:
        raise ValueError("This research screen authorizes Sp ranks at least three only.")
    if len(weight) != 5 or min(weight) < 0 or weight[0] < weight[1] or not weight[2] >= weight[3] >= weight[4]:
        raise ValueError("Use a nonnegative native dominant highest weight.")
    length_maximum = sum(weight)
    cochains = []
    for length in range(length_maximum+2):
        stable_rank = max(1, length)
        stable = dimensions(stable_rank, weight, length)
        finite = dimensions(rank, weight, length)
        relation = {str(k): stable.get(str(k), 0)-finite.get(str(k), 0)
                    for k in sorted(set(map(int, stable)) | set(map(int, finite)))}
        assert all(value >= 0 for value in relation.values())
        relation = {k: v for k, v in relation.items() if v}
        cochains.append(dict(length=length, stable_comparison_rank=stable_rank,
                             stable_by_fermion_degree=stable, finite_by_fermion_degree=finite,
                             relation_by_fermion_degree=relation,
                             stable_dimension=sum(stable.values()), finite_dimension=sum(finite.values()),
                             relation_dimension=sum(relation.values())))
    blocks = []
    for length in range(length_maximum+1):
        middle, outgoing = cochains[length:length+2]
        bound = min(middle["finite_dimension"], outgoing["relation_dimension"])
        status = "exact_no_fortuity" if bound == 0 else "unresolved_requires_differentials"
        reason = ("empty_finite_source" if middle["finite_dimension"] == 0 else
                  "injective_outgoing_specialization" if outgoing["relation_dimension"] == 0 else
                  "nonzero_relation_bound_is_not_a_positive_class")
        blocks.append(dict(length=length, fortuitous_dimension_interval=[0, bound], status=status, reason=reason))
    return dict(rank=rank, native_weight=list(weight), cochains=cochains, blocks=blocks)


def source_pins():
    paths = [HERE/"screen.py", HERE/"REGISTER.json", RUNTIME/"sp_dimensions.py", RUNTIME/"sp_environment.py",
             RUNTIME.parent/"cluster-next-v2.nosync/work/so8-bmn/src/exact_dims.py"]
    return {str(path.relative_to(ROOT)): digest(path) for path in paths}


def run_registered(output):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    registration = json.loads((HERE/"REGISTER.json").read_text())
    pins = source_pins()
    rows = []
    # Complete source list is fixed before computing any dimension.
    tasks = [(rank, tuple(dotted)+theta)
             for total in registration["flavour_totals"]
             for theta in dominant_triples(total)
             for dotted in registration["dotted_weights"]
             for rank in registration["ranks"]]
    for rank, weight in tasks:
        before = time.monotonic_ns()
        row = screen_weight(rank, weight)
        row["wall_ns"] = time.monotonic_ns()-before
        rows.append(row)
        output.parent.mkdir(parents=True, exist_ok=True)
        partial = dict(status="partial", completed_columns=len(rows), registered_columns=len(tasks), rows=rows,
                       source_pins=pins)
        output.with_name(output.stem+".partial.json").write_text(json.dumps(partial, indent=2)+"\n")
        print(json.dumps(dict(rank=rank, weight=weight, seconds=row["wall_ns"]/10**9,
                              excluded=sum(b["status"] == "exact_no_fortuity" for b in row["blocks"]),
                              blocks=len(row["blocks"]))), flush=True)
    blocks = [block for row in rows for block in row["blocks"]]
    controls = []
    for control in registration["positive_controls"]:
        row = next(row for row in rows if row["rank"] == control["rank"] and row["native_weight"] == control["weight"])
        block = next(block for block in row["blocks"] if block["length"] == control["length"])
        assert block["status"] == "unresolved_requires_differentials"
        controls.append(dict(**control, retained_interval=block["fortuitous_dimension_interval"]))
    result = dict(schema="full-jet-relation-screen-v1", status="complete_exact_character_screen",
                  scientific_scope="Fortuitous quotient intervals only; no cohomology rank or positive discovery asserted.",
                  registered_columns=len(tasks), completed_columns=len(rows),
                  blocks=len(blocks), exact_no_fortuity_blocks=sum(b["status"] == "exact_no_fortuity" for b in blocks),
                  unresolved_blocks=sum(b["status"] != "exact_no_fortuity" for b in blocks),
                  positive_controls_retained=controls, rows=rows, source_pins=pins,
                  elapsed_wall_ns=time.monotonic_ns()-start_wall, processor_ns=time.process_time_ns()-start_cpu,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  content_pattern_cache=_content_patterns.cache_info()._asdict())
    assert pins == source_pins(), "Source changed during computation."
    output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({key: value for key, value in result.items() if key not in ("rows", "source_pins")}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registered-window", action="store_true")
    parser.add_argument("--rank", type=int)
    parser.add_argument("--weight", type=int, nargs=5)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.registered_window:
        run_registered(args.out)
    else:
        if args.rank is None or args.weight is None:
            parser.error("Supply --registered-window or --rank and --weight.")
        args.out.write_text(json.dumps(screen_weight(args.rank, tuple(args.weight)), indent=2)+"\n")
