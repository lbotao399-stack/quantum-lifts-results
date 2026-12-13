"""Replay every required native second reverse-Ward symbol through five slots.

This is the complete active-symbol domain for source length twelve in the
registered level-29 chain.  No projector or representative selection occurs.
The historical native implementation is imported unchanged after hash checks.
"""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import sys
from tempfile import TemporaryDirectory
from time import monotonic_ns, process_time_ns


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/su3_second_reverse_ward_20261207"))
from second_reverse_ward import INPUTS, Operators, digest


def timeout(signum, frame):
    raise TimeoutError("The registered one-CPU replay cap was reached")


def calculate(seconds):
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    signal.signal(signal.SIGALRM, timeout)
    signal.alarm(seconds)
    started, processor = monotonic_ns(), process_time_ns()
    totals = Counter()
    checksum = sha256()
    with TemporaryDirectory(prefix="su3-five-slot-") as temporary:
        production = Path(temporary)
        old = production / "algorithms/su3_j30_classical_ranks/bmn_return/reverse_ward.py"
        old.parent.mkdir(parents=True)
        shutil.copyfile(HERE / "inputs/reverse_ward.py", old)
        runtime = "algorithms/su3_independent_prime_20261118"
        (production / runtime).symlink_to(ROOT / runtime, target_is_directory=True)
        for name, pin in INPUTS.items():
            if digest(production / name) != pin:
                raise ValueError("Different inherited native source: " + name)
        op = Operators(production)
        letters = op.old.letters(5)
        for length in (2, 3):
            for labels in combinations_with_replacement(letters, length):
                if sum(map(op.old.letter_degree, labels)) > 5:
                    continue
                # The exact native flavour shift is (-2,-1,-2).
                if any(sum(i in letter[2] for letter in labels) < (1 if i == 1 else 2)
                       for i in range(3)):
                    continue
                totals["letter_multisets"] += 1
                for colours in product(range(8), repeat=length):
                    word = tuple(zip(labels, colours))
                    if not op.old.canonical(word)[0]:
                        continue
                    residual, terms = op.defect(word)
                    if residual:
                        raise ArithmeticError(("Nonzero second reverse-Ward residual", word, residual))
                    totals["inputs"] += 1
                    totals[f"{length}_letter_inputs"] += 1
                    totals["equations"] += len(set().union(*(part.keys() for part in terms)))
                    totals["nonzero_composite_coefficients"] += sum(map(len, terms))
                    for index, part in enumerate(terms):
                        totals[f"composite_{index}_coefficients"] += len(part)
                    checksum.update(repr((word, tuple(tuple((z, str(c)) for z, c in sorted(part.items()))
                                                       for part in terms))).encode())
                op.clear_coordinate_caches()
                print(json.dumps({"completed_letter_multisets": totals["letter_multisets"],
                                  "inputs": totals["inputs"], "equations": totals["equations"]}), flush=True)
    signal.alarm(0)
    assert {key: totals[key] for key in ("letter_multisets", "inputs", "2_letter_inputs", "3_letter_inputs",
                                       "equations", "nonzero_composite_coefficients")} == {
        "letter_multisets": 5, "inputs": 2048, "2_letter_inputs": 64, "3_letter_inputs": 1984,
        "equations": 12288, "nonzero_composite_coefficients": 24576}
    return {
        "scope": "All native two- and three-input symbols with at most five active Taylor slots, all eight input colours, exact rational arithmetic.",
        "maximum_input_slots": 5,
        "counts": totals,
        "nonzero_residuals": 0,
        "composite_coefficient_sha256": checksum.hexdigest(),
        "native_input_sha256": INPUTS,
        "recovered_native_source_commit": "0b2e1a6724361fb2666089bfbe0c1a36a23d48a1",
        "inherited_operator_implementation_sha256": digest(ROOT / "algorithms/su3_second_reverse_ward_20261207/second_reverse_ward.py"),
        "first_order_inputs": {
            name: digest(ROOT / "algorithms/su_full_jet_census_20261206/data" / name)
            for name in ("reverse-ward-nine.json", "reverse-ward-nine-native.json")
        },
        "resources": {"processor_count": 1, "elapsed_cap_seconds": seconds,
                      "elapsed_nanoseconds": monotonic_ns() - started,
                      "processor_nanoseconds": process_time_ns() - processor,
                      "peak_resident_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
        "projection_constructed": False,
        "positive_second_differential_claimed": False,
        "score_change": 0,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seconds", type=int, default=180)
    arguments = parser.parse_args()
    result = calculate(arguments.seconds)
    arguments.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"complete": True, "counts": result["counts"], "resources": result["resources"]}), flush=True)
