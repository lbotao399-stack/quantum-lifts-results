"""Authenticate F4 extension evidence and check its exact dimension logic.

This does not regenerate representation coordinates or the marked tensors.
The archived integer Gram calculation remains an explicitly named input.
"""

import base64
import hashlib
import json
import lzma
from pathlib import Path


HERE = Path(__file__).resolve().parent
PACKET = HERE.parent / "f4_seventh_extension_20261212"
PREVIOUS = HERE.parent / "f4_complete_source_20261124"


def rank_mod(matrix, prime):
    work = [[value % prime for value in row] for row in matrix]
    rank = 0
    for column in range(len(work[0])):
        pivot = next((row for row in range(rank, len(work)) if work[row][column]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        inverse = pow(work[rank][column], -1, prime)
        work[rank] = [(value * inverse) % prime for value in work[rank]]
        for row in range(rank + 1, len(work)):
            coefficient = work[row][column]
            if coefficient:
                work[row] = [(value - coefficient * base) % prime
                             for value, base in zip(work[row], work[rank])]
        rank += 1
    return rank


def main():
    receipt = json.loads((PACKET / "receipt.json").read_text())
    native = base64.b64decode((PACKET / "native.b64").read_bytes())
    if hashlib.sha256(native).hexdigest() != receipt["input_sha256"]:
        raise ValueError("Native algebra archive hash differs")
    checked = {}
    for name in ("full.txt", "exact_result.txt", "gram_result.txt"):
        digest = hashlib.sha256((PACKET / name).read_bytes()).hexdigest()
        if digest != receipt["sha256"][name]:
            raise ValueError("Archived result hash differs: " + name)
        checked[name] = digest
    encoded = b"".join((PACKET / ("kernel-%d.xz.b64" % index)).read_bytes() for index in (1, 2))
    data = lzma.decompress(base64.b64decode(encoded))
    if hashlib.sha256(data).hexdigest() != receipt["sha256"]["kernel.txt"]:
        raise ValueError("Integer kernel hash differs")
    kernel = [list(map(int, row.split())) for row in data.splitlines()]
    if len(kernel) != 239 or any(len(row) != 5 for row in kernel):
        raise ValueError("Incomplete integer kernel")
    ranks = {str(prime): rank_mod(kernel, prime) for prime in (1000003, 1000033)}
    if set(ranks.values()) != {5}:
        raise ValueError("Integer kernel columns are not independent")
    prior = json.loads((PREVIOUS / "seventh_ward_complete_inventory.json").read_text())
    quotients = {"".join(map(str, row["scalar_colour_dynkin_labels"])): row["remaining_scalar_copies"]
                 for row in prior["scalar_colour_types"]}
    if quotients != receipt["scalar_quotient_copies"]:
        raise ValueError("Scalar-quotient input disagrees with prior full inventory")
    total = 0
    homogeneous = 0
    scalar_copies = 0
    types = []
    for line in (PACKET / "full.txt").read_text().splitlines():
        name, ghosts, scalars, cumulative = line.split()
        ghosts, scalars, cumulative = int(ghosts), int(scalars), int(cumulative)
        total += ghosts * scalars
        scalar_copies += scalars
        if total != cumulative:
            raise ValueError("Full type inventory cumulative sum differs")
        if ghosts:
            homogeneous += ghosts * quotients[name]
        types.append((name, ghosts, scalars))
    if (len(types), sum(bool(row[1]) for row in types), scalar_copies, total, homogeneous) != (53, 35, 202, 239, 87):
        raise ValueError("Complete dual-domain dimensions differ")
    gram = (PACKET / "gram_result.txt").read_text().splitlines()
    if gram != receipt["independent_gram"]:
        raise ValueError("Gram log and receipt disagree")
    for row in gram[3:]:
        if list(map(int, row.split()))[1:] != [234, 149, 152, 3, 5]:
            raise ValueError("Archived rank tuple differs")
    if 239 - 149 - 87 != 3:
        raise ArithmeticError("Extension inequality does not close")
    if (239 - 234) - 3 != 2:
        raise ArithmeticError("Joint annihilator dimension differs")
    dimensions = {"pure_ghost_image": 79101 - 239,
                  "matter_increment": 239 - 87,
                  "differentiated_scalar_increment": 87 - 2,
                  "full_classical_image": 79101 - 2,
                  "source_cycles_before_quotients": 663400 - (79101 - 2),
                  "homogeneous_first_corrections": 23895 - 2959,
                  "admissible_source_correction_pairs": 663400 - (79101 - 2) + (23895 - 2959)}
    result = {"packet_commit": "ee4585bc41bc4fd8e2e06567b2e6139b019ab47a",
              "reviewer_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "authenticated_native_gzip_sha256": hashlib.sha256(native).hexdigest(),
              "authenticated_archival_results": checked,
              "integer_kernel_sha256": hashlib.sha256(data).hexdigest(),
              "integer_kernel_dimensions": [239, 5],
              "fresh_integer_kernel_rank_modulo": ranks,
              "complete_dual_dimension": total,
              "scalar_restriction_kernel_dimension": homogeneous,
              "dimension_consequences": dimensions,
              "scope": "Fresh archive authentication, full type arithmetic and exact kernel-independence lower bounds; the marked-map Gram annihilation and its ranks are retained archival evidence, not freshly rerun",
              "fresh_marked_tensor_reconstruction": False,
              "score_claim": 0}
    (HERE / "f4-archive-review.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
