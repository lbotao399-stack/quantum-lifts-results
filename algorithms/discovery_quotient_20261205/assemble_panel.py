#!/usr/bin/env python3
"""Authenticate the complete registered panel and derive adjacent cohomology.

This is a verifier/packager of already generated outputs. It is not a
constructor and supplies no saved target information to solve.py.
"""
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_text())


def main():
    registration = load(HERE/"REGISTER.json")
    rows, certificates, complexes = [], {}, {}
    for task in registration["prospective_validation_tasks"]:
        name = f"sp{task['rank']}-y{task['length']}"
        directory = HERE/"certificates"/name
        constructor = load(directory/"receipt.json")
        certificate = load(directory/"finite_certificate.json")
        review = load(directory/"verification.json")
        assert constructor["passed"] and certificate["passed"] and review["passed"]
        assert (certificate["rank"], certificate["weight"], certificate["source_length"]) == (
            task["rank"], task["weight"], task["length"])
        for filename, expected in constructor["output_sha256"].items():
            assert sha(directory/filename) == expected
        for filename, expected in review["packet_sha256"].items():
            assert sha(directory/filename) == expected
        for key in ("fortuitous_quotient_dimension", "stable_image_rank_over_Q",
                    "finite_image_rank_over_Q", "identity_image_rank_over_Q"):
            assert certificate[key] == review[key]
        assert certificate["stable_image_rank_over_Q"] - certificate["finite_image_rank_over_Q"] \
               - certificate["identity_image_rank_over_Q"] == certificate["fortuitous_quotient_dimension"]
        certificates[name] = certificate
        complexes[name] = load(directory/"formal_complex.json.gz")
        row = dict(name=name, rank=task["rank"], weight=task["weight"], length=task["length"],
                   formal_source_dimension=certificate["formal_source_dimension"],
                   formal_outgoing_dimension=certificate["formal_outgoing_dimension"],
                   finite_source_dimension=certificate["finite_source_dimension"],
                   finite_outgoing_dimension=certificate["finite_outgoing_dimension"],
                   source_identity_dimension=certificate["complete_identity_dimension"],
                   stable_image_rank=certificate["stable_image_rank_over_Q"],
                   finite_image_rank=certificate["finite_image_rank_over_Q"],
                   identity_image_rank=certificate["identity_image_rank_over_Q"],
                   fortuitous_quotient_dimension=certificate["fortuitous_quotient_dimension"],
                   constructor_wall_ns=constructor["wall_ns"],
                   constructor_parent_cpu_ns=constructor["parent_cpu_ns"],
                   constructor_child_cpu_seconds=constructor["child_cpu_seconds"],
                   constructor_peak_parent_rss_kib=constructor["peak_parent_rss_kib"],
                   independent_wall_ns=review["wall_ns"], independent_peak_rss_kib=review["peak_rss_kib"],
                   independent_native_frame_coordinates=review["complete_native_frame_coordinates"],
                   independent_literal_Q0_rows=review["independent_literal_Q0_rows"],
                   independent_bounded_CRT_zero_coordinates=review["complete_bounded_CRT_zero_coordinates"],
                   constructor_receipt_sha256=sha(directory/"receipt.json"),
                   certificate_sha256=sha(directory/"finite_certificate.json"),
                   verification_sha256=sha(directory/"verification.json"))
        wrapper_path = directory/"runner-run.json"
        if wrapper_path.exists():
            wrapper = load(wrapper_path)
            assert wrapper["passed"] and wrapper["exit_code"] == 0 and wrapper["source_files_unchanged"]
            assert sha(directory/"receipt.json") == wrapper["constructor_receipt_sha256"]
            assert hashlib.sha256(gzip.decompress((directory/"execution.log.gz").read_bytes())).hexdigest() == wrapper["log_sha256"]
            row["execution_provenance"] = "Start/end source-pinned serial wrapper; exit0 retained."
            row["wrapper_sha256"] = sha(wrapper_path)
            row["process_group_timeout_seconds"] = wrapper.get("timeout_seconds")
        else:
            assert name == "sp3-y10"
            row["execution_provenance"] = "Direct root invocation; constructor-end source pins and retained log only. No initial wrapper/timer receipt is asserted."
        if (directory/"verification_guard_supplement.json").exists():
            supplement = load(directory/"verification_guard_supplement.json")
            assert supplement["passed"]
            row["verification_guard_supplement_sha256"] = sha(directory/"verification_guard_supplement.json")
        rows.append(row)

    # These complete native bases agree literally, not just by dimension.
    assert complexes["sp3-y8"]["bases"]["9"] == complexes["sp3-y9"]["bases"]["9"]
    assert complexes["sp3-y9"]["bases"]["10"] == complexes["sp3-y10"]["bases"]["10"]
    c8, c9, c10 = [certificates[f"sp3-y{length}"] for length in (8, 9, 10)]
    assert c8["formal_outgoing_dimension"] == c9["formal_source_dimension"]
    assert c9["formal_outgoing_dimension"] == c10["formal_source_dimension"]
    assert c8["finite_outgoing_dimension"] == c9["finite_source_dimension"]
    assert c9["finite_outgoing_dimension"] == c10["finite_source_dimension"]
    stable_h9 = c9["formal_source_dimension"]-c8["stable_image_rank_over_Q"]-c9["stable_image_rank_over_Q"]
    finite_h9 = c9["finite_source_dimension"]-c8["finite_image_rank_over_Q"]-c9["finite_image_rank_over_Q"]
    stable_h10 = c10["formal_source_dimension"]-c9["stable_image_rank_over_Q"]-c10["stable_image_rank_over_Q"]
    finite_h10 = c10["finite_source_dimension"]-c9["finite_image_rank_over_Q"]-c10["finite_image_rank_over_Q"]
    identity_h10 = c10["complete_identity_dimension"]-c9["identity_image_rank_over_Q"]-c10["identity_image_rank_over_Q"]
    outgoing_identity = c10["formal_outgoing_dimension"]-c10["finite_outgoing_dimension"]
    # At total native degree11 there is no length12 cochain: each letter
    # has strictly positive total degree. Thus the outgoing map at11 is0.
    assert sum(c10["weight"]) == c10["source_length"]+1
    identity_h11 = outgoing_identity-c10["identity_image_rank_over_Q"]
    assert (stable_h9, finite_h9, stable_h10, finite_h10, identity_h10, identity_h11) == (0, 1, 29, 14, 16, 0)
    assert c10["fortuitous_quotient_dimension"] == 0
    specialization_image = finite_h10
    specialization_kernel = stable_h10-specialization_image
    assert identity_h10-c9["fortuitous_quotient_dimension"] == specialization_kernel
    result = dict(schema="generic-relative-image-discovery-panel-v1", passed=True,
                  tasks=rows, all_registered_tasks_complete=True,
                  task_count=len(rows), no_candidate_rank_or_identity_input=True,
                  stable_acyclicity_assumed=False,
                  exact_derived_overlapping_complex=dict(
                      rank=3, weight=[3, 3, 5, 0, 0], literal_adjacent_basis_equalities_checked=True,
                      stable_H9=stable_h9, finite_H9=finite_h9,
                      stable_H10=stable_h10, finite_H10=finite_h10,
                      identity_H10=identity_h10, identity_H11=identity_h11,
                      stable_to_finite_H10_image_rank=specialization_image,
                      stable_to_finite_H10_kernel_dimension=specialization_kernel,
                      exact_sequence_dimension_string="0 -> 1 -> 16 -> 29 -> 14 -> 0",
                      qualification="Dimensions and induced-map ranks forced by exact sequence plus independently verified complete adjacent maps; explicit bases for every ordinary cohomology map are not supplied."),
                  independent_total_native_frame_coordinates=sum(r["independent_native_frame_coordinates"] for r in rows),
                  independent_total_literal_Q0_rows=sum(r["independent_literal_Q0_rows"] for r in rows),
                  independent_total_bounded_CRT_zero_coordinates=sum(r["independent_bounded_CRT_zero_coordinates"] for r in rows),
                  failed_attempt="failures/sp4-y9-initial",
                  failure_disclosure="Initial Sp4Y9 stopped on inherited zero-row matrix shape; preserved failure was repaired by exact full-image-rank branch and fresh run. Wrapper also flagged an added unexecuted review file; all original pinned producer files were unchanged.",
                  source_snapshots="source_snapshots/",
                  novelty_claim=None, primitive_quotient_claim=None, quantum_lift_claim=None, score_claim=0,
                  assembly_source_sha256=sha(Path(__file__)), registration_sha256=sha(HERE/"REGISTER.json"))
    (HERE/"PANEL.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print(json.dumps({key: value for key, value in result.items() if key not in ("tasks",)}))


if __name__ == "__main__":
    main()
