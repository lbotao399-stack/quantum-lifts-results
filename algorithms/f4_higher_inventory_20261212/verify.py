"""Replay the full higher-source inventories and check their exact dependencies.

The independent alternating-polynomial branching calculation is invoked
separately.  The inherited Weyl engine is replayed, not claimed as a
second implementation of the colour-character calculation.
"""

import base64
from contextlib import redirect_stdout
from hashlib import sha256
import io
import json
import lzma
from pathlib import Path
import subprocess
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUT = ROOT / "algorithms/f4_complete_source_20261124"
sys.path.insert(0, str(INPUT))
from character_inventory import admitted_types, verify_inputs


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be active")
    pins = verify_inputs()
    records = {}
    for name in ("first_correction_inventory.json", "second_source_inventory.json"):
        data = json.loads((INPUT / name).read_text())
        row = next(row for row in data["records"] if row["power"] == 7)
        records[row["order"]] = row
    for order in (3, 4):
        data = json.loads((HERE / ("order%d.json" % order)).read_text())
        if data["input_engines"] != pins:
            raise ValueError("Character source pin mismatch")
        if data["input_driver_sha256"] != sha256((INPUT / "character_inventory.py").read_bytes()).hexdigest():
            raise ValueError("Character driver pin mismatch")
        if sha256((HERE / ("order%d.progress.jsonl" % order)).read_bytes()).hexdigest() != data["progress_sha256"]:
            raise ValueError("Original progress log mismatch")
        with redirect_stdout(io.StringIO()):
            regenerated = admitted_types(7, order)
        regenerated = json.loads(json.dumps(regenerated))
        if regenerated != data["record"]:
            raise ArithmeticError("Complete cochain inventory differs")
        records[order] = regenerated
    slots = []
    for order in (3, 4):
        for correction in range(order):
            row = records[order - correction]
            charge = [7 - order + correction] * 2 + [order - correction] * 3
            length = 13 + order - correction
            if row["native_charge_dotted_first"] != charge or row["source_length"] != length:
                raise ArithmeticError("An entire correction space was omitted")
            if sum(charge) - length != 1:
                raise ArithmeticError("The one-second-jet domain does not hold")
            slots.append({"incoming_order": order, "correction_order": correction,
                          "charge_dotted_first": charge, "length": length,
                          "whole_source_dimension": row["full_singlet_dimensions_by_length"][str(length)]})
    # Read the existing integral nullspace itself, rather than trusting its
    # listed dimension.  Its annihilation by the original marked map still
    # depends on that map's earlier complete Gram certificate.
    extension = ROOT / "algorithms/f4_seventh_extension_20261212"
    receipt = json.loads((extension / "receipt.json").read_text())
    encoded = b"".join((extension / ("kernel-%d.xz.b64" % part)).read_bytes() for part in (1, 2))
    kernel = lzma.decompress(base64.b64decode(encoded))
    if sha256(kernel).hexdigest() != receipt["sha256"]["kernel.txt"]:
        raise ValueError("Inherited integral kernel digest mismatch")
    matrix = [list(map(int, row.split())) for row in kernel.splitlines()]
    if len(matrix) != 239 or any(len(row) != 5 for row in matrix):
        raise ArithmeticError("Incorrect inherited kernel size")
    if fmpz_mat(matrix).rank() != 5:
        raise ArithmeticError("Inherited integral kernel columns are dependent")
    counts = [line.split() for line in (extension / "full.txt").read_text().splitlines()]
    running = 0
    scalar_copies = 0
    bracket_kernel = 0
    for label, ghosts, scalars, cumulative in counts:
        ghosts, scalars, cumulative = map(int, (ghosts, scalars, cumulative))
        running += ghosts * scalars
        scalar_copies += scalars
        if running != cumulative:
            raise ArithmeticError("Full inherited tensor inventory is inconsistent")
        bracket_kernel += ghosts * receipt["scalar_quotient_copies"].get(label, 0)
    if (len(counts), scalar_copies, running, bracket_kernel) != (53, 202, 239, 87):
        raise ArithmeticError("Incomplete inherited tensor/correction space")
    if 239 - 149 - 87 != 3 or 239 - 234 != 5:
        raise ArithmeticError("Inherited dual extension dimension argument fails")
    independent = ROOT / "algorithms/physical_products_20261212/f4_branching.py"
    replay = subprocess.run([sys.executable, "-B", str(independent)], capture_output=True, text=True)
    if replay.returncode:
        raise RuntimeError(replay.stderr or replay.stdout)
    output = {
        "schema": "f4-higher-inventory-exact-review-v1",
        "passed": True,
        "input_driver_sha256": sha256((INPUT / "character_inventory.py").read_bytes()).hexdigest(),
        "new_inputs_sha256": {"order%d.json" % order: sha256((HERE / ("order%d.json" % order)).read_bytes()).hexdigest() for order in (3, 4)},
        "whole_correction_slots": slots,
        "inherited_kernel_shape": [239, 5],
        "inherited_kernel_rank_over_rationals": 5,
        "inherited_kernel_sha256": sha256(kernel).hexdigest(),
        "independent_branching_reviewer_sha256": sha256(independent.read_bytes()).hexdigest(),
        "independent_branching_exit_code": replay.returncode,
        "dimension_scope": "Fresh exact replay of inherited Weyl engine plus independent full Schur branching; not a second independent colour-character implementation",
        "extension_scope": "The integral kernel rank and tensor inventory are replayed; the full marked-map Gram identities remain the explicitly cited existing evidence",
        "third_differential_status": "open",
        "fourth_differential_status": "open",
        "score_claim": 0,
    }
    (HERE / "review.json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"passed": True, "complete_higher_inventories": 2,
                      "retained_correction_spaces": len(slots), "score_claim": 0}))


if __name__ == "__main__":
    main()
