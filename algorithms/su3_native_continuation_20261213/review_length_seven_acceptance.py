"""Combine the two-prime native minors with the exact eight-class lower bound."""
import gzip
from hashlib import sha256
import json
from pathlib import Path

from review_streaming import determinant_integer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OTHER = ROOT/"algorithms/su3_remaining_orbits_20261213"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def native_receipt(directory, registration_name, length, prime, expected_rank):
    registration_path = HERE/registration_name
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["new_source_sha256"].items():
        assert digest(HERE/name) == expected
    receipt_path = directory/"attempt-001.json"
    receipt = json.loads(receipt_path.read_bytes())
    assert receipt["status"] == "validated_minor" and receipt["exit_code"] == 0
    assert receipt["registration_sha256"] == digest(registration_path)
    path = directory/receipt["stdout"]
    assert digest(path) == receipt["stdout_sha256"]
    raw = json.loads(path.read_bytes())
    assert raw["sector"] == [1,0,0,6,5] and raw["gauge"] == "SU3"
    assert (raw["length"],raw["prime"]) == (length,prime)
    minor = raw["outgoing"]
    assert minor["rank"] == expected_rank and 0 < minor["det"] < prime
    assert len(minor["rows"]) == len(set(minor["rows"])) == expected_rank
    assert len(minor["columns"]) == len(set(minor["columns"])) == expected_rank
    assert all(0 <= row < raw["outgoing_rows"] for row in minor["rows"])
    assert all(0 <= column < raw["cochains"] for column in minor["columns"])
    assert minor["columns"] == sorted(minor["columns"])
    if length == 7:
        assert (raw["cochains"],raw["target_cochains"]) == (7379,6006)
        assert raw["minor_goal"] == 3820 and raw["calculation"] == "edge"
        checkpoint_path = directory/receipt["checkpoint"]
        assert digest(checkpoint_path) == receipt["checkpoint_sha256"]
        checkpoint = json.loads(checkpoint_path.read_bytes())
        assert checkpoint["stage"] == "classical_minor_goal_reached"
        assert checkpoint["minor"] == minor
    else:
        assert (raw["cochains"],raw["target_cochains"]) == (5292,7379)
    return dict(length=length, prime=prime, rank_lower_bound=expected_rank,
                determinant_mod_prime=minor["det"], literal_rows=raw["outgoing_rows"],
                complete_source=raw["cochains"], complete_target=raw["target_cochains"],
                attempt_sha256=digest(receipt_path), result_sha256=digest(path),
                registration_sha256=digest(registration_path))


def main():
    dimensions_path = OTHER/"dimension_receipt.json"
    dimensions = json.loads(dimensions_path.read_bytes())
    assert dimensions["complete_cochain_dimensions"]["7"] == 7379
    records = []
    for prime, incoming, outgoing in (
        (1000003, OTHER/"data/stream-prime1000003/length-6", HERE/"data/extended-target-y7"),
        (1000033, HERE/"data/review-target-y6-prime1000033", HERE/"data/review-target-y7-prime1000033-extended")):
        records.append(dict(prime=prime,
            incoming=native_receipt(incoming,"REGISTRATION.json",6,prime,3551),
            outgoing=native_receipt(outgoing,"EXTENDED_REGISTRATION.json",7,prime,3820)))
    manifest_path = HERE/"closed_seven_primitive_archive.json"
    manifest = json.loads(manifest_path.read_bytes())
    archive_path = HERE/manifest["archive"]
    assert digest(archive_path) == manifest["archive_sha256"]
    assert archive_path.stat().st_size == manifest["archive_bytes"]
    decompressed = gzip.decompress(archive_path.read_bytes())
    assert sha256(decompressed).hexdigest() == manifest["decompressed_sha256"]
    assert len(decompressed) == manifest["decompressed_bytes"]
    assert digest(HERE/"closed_seven_primitive_registration.json") == manifest["registration_sha256"]
    constructive_path = HERE/"review_constructive_minors.json"
    constructive = json.loads(constructive_path.read_bytes())
    assert digest(HERE/"review_constructive_minors.py") == constructive["implementation_sha256"]
    assert constructive["seven_archive_sha256"] == manifest["archive_sha256"]
    assert constructive["seven_decompressed_sha256"] == manifest["decompressed_sha256"]
    selected = next(case for case in constructive["cases"] if case["length"] == 7)
    matrix = selected["matrix_recomputed_from_literal_three_colour_traces"]
    assert len(matrix) == 8 and all(len(row) == 8 for row in matrix)
    determinant = determinant_integer(matrix)
    assert determinant == selected["exact_determinant_by_permutations"] == 369768517790072832
    upper = 7379-3551-3820
    assert upper == len(matrix) == 8
    result = dict(schema="su3-length-seven-two-prime-acceptance-v1",passed=True,
                  review_source_sha256=digest(Path(__file__)),
                  complete_dimension_receipt_sha256=digest(dimensions_path),
                  native_receipts=records, complete_source_dimension=7379,
                  exact_incoming_rank=3551, exact_outgoing_rank=3820,
                  exact_cohomology_dimension=8, exact_Cartan_kernel_dimension=0,
                  exact_Cartan_minor_determinant=determinant,
                  complete_eight_class_archive_sha256=digest(archive_path),
                  archive_manifest_sha256=digest(manifest_path),
                  direct_colour_review_sha256=digest(constructive_path),
                  inherited_closure_proof="CLOSED_SEVEN.md: six free-trace closed products plus two full finite-colour primitive descendants, with exact operator intertwining residuals and highest-class lifting.",
                  two_registered_primes_accepted=[1000003,1000033],
                  scope="Complete length-seven rotation-highest sector(6,5,1,0,0), with all7379 native source coordinates. Other lengths and full differential acceptance remain separate.",
                  score_change=0)
    (HERE/"review_length_seven_acceptance.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
