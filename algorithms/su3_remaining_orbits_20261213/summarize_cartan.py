"""Combine independently seeded native minors into rational kernel bounds.

This does not infer rational zero entries from modular zero entries. Only
nonzero determinants and the exact Q0/Q0 and Cartan/Q0 identities enter
the upper-bound argument. Interrupted outputs are excluded explicitly.
"""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

from cartan_pass import validate


PACKAGE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def minor(value, rows, columns, prime):
    rank = value["rank"]
    assert 0 <= rank <= min(rows, columns) and 0 < value["det"] < prime
    for name, size in (("rows", rows), ("columns", columns)):
        indices = value[name]
        assert len(indices) == len(set(indices)) == rank
        assert all(0 <= x < size for x in indices)
    return rank


def integer_determinant(matrix):
    """Re-evaluate an exact selected coefficient minor over the rationals."""
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    work = [[Fraction(entry) for entry in row] for row in matrix]
    determinant = Fraction(1)
    for column in range(size):
        pivot = next((row for row in range(column, size) if work[row][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            determinant = -determinant
        value = work[column][column]
        determinant *= value
        for row in range(column+1, size):
            factor = work[row][column] / value
            for index in range(column+1, size):
                work[row][index] -= factor * work[column][index]
            work[row][column] = 0
    assert determinant.denominator == 1
    return determinant.numerator


def closed_class_bounds(stream_package):
    """Use complete literal closed-class receipts, not guessed dimensions.

    The separately registered calculation checks every classical and raising
    coefficient in two literal engines. Here the saved integer Cartan minors
    are independently reconstructed from the complete polynomial coefficients
    and re-evaluated, with every source and receipt authenticated.
    """
    source_registration = json.loads((stream_package / "closed_six_registration.json").read_bytes())
    for name, expected in source_registration["source_sha256"].items():
        assert digest(stream_package / name) == expected
    input_directory = stream_package / "inputs/prior_literal"
    manifest = json.loads((input_directory / "manifest.json").read_bytes())
    assert digest(input_directory / "manifest.json") == source_registration["prior_inputs_manifest_sha256"]
    for name, expected in manifest["files"].items():
        assert digest(input_directory / name) == expected
    assert digest(PACKAGE.parents[1] / source_registration["native_letter_path"]) == source_registration["native_letter_sha256"]
    bounds, evidence = {}, []
    for length, count, name in ((5, 2, "closed_classes"), (6, 19, "closed_six")):
        path = stream_package / (name + ".json")
        raw = json.loads(path.read_bytes())
        assert raw["registration_sha256"] == digest(stream_package / (name + "_registration.json"))
        assert raw["weight"] == [6, 5, 1, 0, 0] and raw["length"] == length
        assert raw["prior_inputs"] == manifest
        assert raw["native_letter_sha256"] == source_registration["native_letter_sha256"]
        assert len(raw["representatives"]) == len(raw["cartan_polynomials"]) == len(raw["checks"]) == count
        assert all(check["classical_residual_terms"] == check["dotted_raising_terms"] == 0
                   for check in raw["checks"])
        coefficients = [{(str(mask), even): value for mask, even, value in poly}
                        for poly in raw["cartan_polynomials"]]
        selected = raw["cartan_minor"]
        labels = (selected["monomials"] if length == 5 else
                  [(label["mask"], label["even"]) for label in selected["row_labels"]])
        matrix = [[poly.get((str(mask), even), 0) for poly in coefficients]
                  for mask, even in labels]
        assert matrix == selected["matrix"] and len(matrix) == count
        determinant = integer_determinant(matrix)
        assert determinant == selected["determinant"] != 0
        if "independent_fraction_determinant" in selected:
            assert selected["independent_fraction_determinant"] == determinant
        bounds[length] = count
        evidence.append(dict(kind="complete_literal_closed_classes", length=length,
                             source=str(path.relative_to(PACKAGE.parents[1])), sha256=digest(path),
                             classical_dimension_lower_bound=count,
                             exact_integer_Cartan_minor_determinant=determinant))
    for length, count, name, owner in ((7, 8, "closed_seven_primitive", stream_package),
                                        (8, 6, "closed_eight", PACKAGE)):
        path = owner / (name + ".json")
        registration_path = owner / (name + "_registration.json")
        archive_record = None
        if length == 7:
            archive_path = owner / "closed_seven_primitive_archive.json"
            archive_record = json.loads(archive_path.read_bytes())
            path = owner / archive_record["archive"]
            assert digest(path) == archive_record["archive_sha256"]
            compressed = path.read_bytes()
            assert len(compressed) == archive_record["archive_bytes"]
            decompressed = gzip.decompress(compressed)
            assert len(decompressed) == archive_record["decompressed_bytes"]
            assert sha256(decompressed).hexdigest() == archive_record["decompressed_sha256"]
            raw = json.loads(decompressed)
            assert raw["registration_sha256"] == archive_record["registration_sha256"]
        else:
            raw = json.loads(path.read_bytes())
        registration = json.loads(registration_path.read_bytes())
        assert raw["registration_sha256"] == digest(registration_path)
        pins = registration.get("input_sha256", registration.get("source_sha256"))
        for relative, expected in pins.items():
            assert digest(PACKAGE.parents[1] / relative) == expected
        assert raw["weight"] == [6, 5, 1, 0, 0] and raw["length"] == length
        assert raw["prior_inputs"] == manifest and raw["selected_rank"] == count
        if length == 7:
            assert raw["status"] == "eight_independent_classically_closed_highest_classes"
            assert raw["inherited_seed_review_sha256"] == digest(PACKAGE.parents[1] / registration["seed_review"])
            assert len(raw["identities"]) == 2
            assert all(identity["literal_classical_intertwining_residual_terms"] ==
                       identity["literal_raising_intertwining_residual_terms"] == 0 and
                       identity["closure_uses_inherited_finite_colour_seed"]
                       for identity in raw["identities"])
            product_receipt = json.loads((stream_package / "closed_seven.json").read_bytes())
            assert all(check["classical_residual_terms"] == check["dotted_raising_terms"] == 0
                       for check in product_receipt["checks"])
            polynomials, selected = raw["Cartan_polynomials"], raw["Cartan_minor"]
            columns = list(range(count))
            proof_kind = "literal_products_and_inherited_finite_colour_descendants"
        else:
            assert raw["status"] == "six_independent_closed_classes"
            assert len(raw["representatives"]) == len(raw["checks"]) == len(registration["recipes"]) == 18
            assert all(check["classical_residual_terms"] == check["dotted_raising_terms"] == 0
                       for check in raw["checks"])
            polynomials, selected = raw["cartan_polynomials"], raw["cartan_minor"]
            columns = selected["selected_columns_zero_based"]
            assert len(columns) == len(set(columns)) == count
            assert all(0 <= column < len(polynomials) for column in columns)
            proof_kind = "complete_literal_closed_classes"
        coefficients = [{(str(mask), even): value for mask, even, value in poly}
                        for poly in polynomials]
        matrix = [[coefficients[column].get((label["mask"], label["even"]), 0)
                   for column in columns] for label in selected["row_labels"]]
        assert matrix == selected["matrix"] and len(matrix) == count
        determinant = integer_determinant(matrix)
        assert determinant == selected["determinant"] != 0
        bounds[length] = count
        evidence.append(dict(kind=proof_kind, length=length,
                             source=str(path.relative_to(PACKAGE.parents[1])), sha256=digest(path),
                             classical_dimension_lower_bound=count,
                             exact_integer_Cartan_minor_determinant=determinant))
        if archive_record:
            evidence[-1].update(archive_manifest_sha256=digest(archive_path),
                                decompressed_sha256=archive_record["decompressed_sha256"])
    return bounds, evidence


def calculate():
    registration_path = PACKAGE / "CARTAN_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    dimension_path = PACKAGE / "dimension_receipt.json"
    dimension = json.loads(dimension_path.read_bytes())
    assert dimension["implementation_sha256"] == digest(PACKAGE / "dimension_audit.py")
    assert dimension["complete_cochain_dimensions"] == registration["complete_cochain_dimensions"]
    support_path = PACKAGE / "cartan_support.json"
    support = json.loads(support_path.read_bytes())
    assert support["implementation_sha256"] == digest(PACKAGE / "cartan_support.py")
    assert all(support["exact_diagonal_monomial_dimensions_before_Weyl_invariance"][str(y)] == 0
               for y in range(9, 13))
    dims = {int(k): v for k, v in dimension["complete_cochain_dimensions"].items()}
    edges = {0: 0, 12: 0}
    joint = {}
    evidence = []
    excluded = []
    for original_path in sorted((PACKAGE / "data").glob("prime*/receipt.json")):
        original = json.loads(original_path.read_bytes())
        assert original["registration_sha256"] == digest(registration_path)
        assert original["driver_sha256"] == digest(PACKAGE / "cartan_pass.py")
        assert original["prime"] in registration["primes"]
        for attempt in original["attempts"]:
            raw_path = original_path.parent / attempt["stdout"]
            if attempt["status"] != "validated":
                excluded.append(dict(receipt=str(original_path.relative_to(PACKAGE)),
                                     attempt=attempt["attempt"], length=attempt["length"],
                                     status=attempt["status"]))
                continue
            assert digest(raw_path) == attempt["stdout_sha256"]
            raw = json.loads(raw_path.read_bytes())
            result = validate(raw, registration, original["prime"], attempt["length"])
            length = result["length"]
            edges[length-1] = max(edges.get(length-1, 0), result["incoming"])
            edges[length] = max(edges.get(length, 0), result["outgoing"])
            joint[length] = max(joint.get(length, 0), result["joint"])
            evidence.append(dict(kind="original_complete_adjacent_frames", length=length,
                                 prime=original["prime"], incoming_rank_lower_bound=result["incoming"],
                                 outgoing_rank_lower_bound=result["outgoing"], joint_rank_lower_bound=result["joint"],
                                 source=str(raw_path.relative_to(PACKAGE)), sha256=digest(raw_path)))
    stream_package = PACKAGE.parent / "su3_native_continuation_20261213"
    versions = {}
    for filename in ("REGISTRATION.json", "CHECKPOINT_REGISTRATION.json", "MINOR_GOAL_REGISTRATION.json",
                     "EXTENDED_REGISTRATION.json"):
        path = stream_package / filename
        version = json.loads(path.read_bytes())
        assert version["native_source_sha256"] == registration["native_source_sha256"]
        for name, expected in version["new_source_sha256"].items():
            assert digest(stream_package / name) == expected
        versions[digest(path)] = version
    receipt_paths = set((PACKAGE / "data").glob("**/attempt-[0-9][0-9][0-9].json"))
    receipt_paths.update((stream_package / "data").glob("**/attempt-[0-9][0-9][0-9].json"))
    column_versions = {}
    for filename, driver, selection in (
            ("MINOR_COLUMNS_REGISTRATION.json", "run_minor_columns.py", "selection-plan.json"),
            ("MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json", "run_minor_columns_final_pivots.py",
             "selection-plan-final-pivots.json")):
        path = PACKAGE / filename
        registered = json.loads(path.read_bytes())
        assert registered["native_source_sha256"] == registration["native_source_sha256"]
        for key in ("source_sha256", "input_sha256"):
            for relative, expected in registered[key].items():
                assert digest(PACKAGE.parents[1] / relative) == expected
        plan_path = PACKAGE / "minor_column_inputs" / selection
        column_versions[digest(path)] = (registered, driver, plan_path,
                                         json.loads(plan_path.read_bytes()))
    for receipt_path in sorted(receipt_paths):
        attempt = json.loads(receipt_path.read_bytes())
        args = attempt.get("native_arguments", [])
        if len(args) < 10 or args[:6] != ["SU3", 1, 0, 0, 6, 5]:
            continue
        if attempt.get("schema") == "native-minor-column-attempt-v1":
            column_registration, column_driver, column_plan_path, column_plans = column_versions[attempt["registration_sha256"]]
            assert attempt["driver_sha256"] == digest(PACKAGE / column_driver)
            assert attempt["source_sha256"] == digest(PACKAGE / "native_minor_columns.cpp")
            assert attempt["selection_plan_sha256"] == digest(column_plan_path)
            case = column_registration["cases"][attempt["case"]]
            selected = column_plans[case["selection_plan"]]["selected_full_source_columns"]
            assert len(selected) == case["evaluated_columns"] and selected == sorted(set(selected))
            length, prime = case["length"], case["prime"]
            assert case["complete_source_dimension"] == dims[length]
            assert case["complete_target_dimension"] == dims.get(length+1, 0)
            assert tuple(args[6:10]) == (length, prime, case["seed"], "edge")
            assert args[11] == case["minor_goal"]
            columns_path = receipt_path.parent / attempt["columns"]
            assert digest(columns_path) == attempt["columns_sha256"]
            assert list(map(int, columns_path.read_text().split())) == selected
            label = str(receipt_path.relative_to(PACKAGE.parents[1]))
            if attempt["status"] == "validated_literal_minor":
                raw_path = receipt_path.parent / attempt["stdout"]
                assert digest(raw_path) == attempt["stdout_sha256"]
                raw = json.loads(raw_path.read_bytes())
                assert raw["mode"] == "streamed_native_minor_columns" and raw["calculation"] == "edge"
                assert raw["gauge"] == "SU3" and raw["sector"] == [1, 0, 0, 6, 5]
                assert (raw["length"], raw["prime"], raw["seed"]) == (length, prime, case["seed"])
                assert raw["cochains"] == dims[length] and raw["target_cochains"] == dims.get(length+1, 0)
                assert raw["selected_full_source_columns"] == selected and raw["evaluated_source_columns"] == len(selected)
                lower = minor(raw["outgoing"], raw["outgoing_rows"], dims[length], prime)
                assert lower <= min(len(selected), dims.get(length+1, 0))
                assert set(raw["outgoing"]["columns"]) <= set(selected)
                edges[length] = max(edges.get(length, 0), lower)
                evidence.append(dict(kind="literal_selected_columns_of_complete_native_map", length=length,
                                     prime=prime, outgoing_rank_lower_bound=lower,
                                     complete_source_dimension=dims[length], evaluated_columns=len(selected),
                                     source=str(raw_path.relative_to(PACKAGE.parents[1])), sha256=digest(raw_path)))
            else:
                if "checkpoint_sha256" in attempt:
                    path = receipt_path.parent / attempt["checkpoint"]
                    assert digest(path) == attempt["checkpoint_sha256"]
                    checkpoint = json.loads(path.read_bytes())
                    assert checkpoint["schema"] == "streamed-native-minor-selected-columns-checkpoint-v1"
                    assert (checkpoint["length"], checkpoint["prime"], checkpoint["seed"]) == (length, prime, case["seed"])
                    assert checkpoint["sector"] == [1, 0, 0, 6, 5]
                    assert checkpoint["cochains"] == dims[length] and checkpoint["evaluated_source_columns"] == len(selected)
                    lower = minor(checkpoint["minor"], checkpoint["evaluated_rows"], dims[length], prime)
                    assert lower <= min(len(selected), dims.get(length+1, 0))
                    assert set(checkpoint["minor"]["columns"]) <= set(selected)
                    stage = checkpoint["stage"]
                    assert stage.startswith("classical") or stage == "complete_source_and_registered_columns"
                    edges[length] = max(edges.get(length, 0), lower)
                    evidence.append(dict(kind="finalized_literal_selected_column_checkpoint", length=length,
                                         prime=prime, outgoing_rank_lower_bound=lower, stage=stage,
                                         complete_source_dimension=dims[length], evaluated_columns=len(selected),
                                         source=str(path.relative_to(PACKAGE.parents[1])), sha256=digest(path)))
                excluded.append(dict(receipt=label, status=attempt["status"],
                                     finalized_checkpoint_used="checkpoint_sha256" in attempt))
            continue
        version = versions[attempt["registration_sha256"]]
        assert attempt["driver_sha256"] in {v for k, v in version["new_source_sha256"].items() if k.endswith(".py")}
        label = str(receipt_path.relative_to(PACKAGE.parents[1]))
        if attempt["status"] != "validated_minor":
            # Live, changing checkpoints are not proof inputs. A stopped
            # attempt can contribute its finalized, authenticated minor.
            if "checkpoint_sha256" in attempt:
                checkpoint_path = receipt_path.parent / attempt["checkpoint"]
                assert digest(checkpoint_path) == attempt["checkpoint_sha256"]
                checkpoint = json.loads(checkpoint_path.read_bytes())
                length, prime = checkpoint["length"], checkpoint["prime"]
                assert checkpoint["sector"] == [1, 0, 0, 6, 5]
                assert checkpoint["cochains"] == dims[length]
                assert (length, prime, checkpoint["seed"]) == tuple(args[6:9])
                lower = minor(checkpoint["minor"], checkpoint["evaluated_rows"], dims[length], prime)
                stage = checkpoint["stage"]
                if stage.startswith("classical"):
                    assert lower <= dims.get(length+1, 0)
                    edges[length] = max(edges.get(length, 0), lower)
                elif stage.startswith("joint") or stage.startswith("Cartan") or stage == "all_Cartan_rows_added":
                    joint[length] = max(joint.get(length, 0), lower)
                elif stage != "complete_source":
                    raise ValueError("Unknown native checkpoint stage")
                evidence.append(dict(kind="finalized_checkpoint_lower_bound", length=length, stage=stage,
                                     prime=prime,
                                     source=str(checkpoint_path.relative_to(PACKAGE.parents[1])),
                                     sha256=digest(checkpoint_path), rank_lower_bound=lower))
                if stage.startswith("classical"):
                    evidence[-1]["outgoing_rank_lower_bound"] = lower
                elif stage.startswith("joint") or stage.startswith("Cartan") or stage == "all_Cartan_rows_added":
                    evidence[-1]["joint_rank_lower_bound"] = lower
            excluded.append(dict(receipt=label, status=attempt["status"],
                                 finalized_checkpoint_used="checkpoint_sha256" in attempt))
            continue
        raw_path = receipt_path.parent / attempt["stdout"]
        assert digest(raw_path) == attempt["stdout_sha256"]
        raw = json.loads(raw_path.read_bytes())
        length, prime = raw["length"], raw["prime"]
        assert raw["mode"] == "streamed_native_Cartan_minor" and raw["gauge"] == "SU3"
        assert raw["sector"] == [1, 0, 0, 6, 5] and raw["j"] == 35
        assert (length, prime, raw["seed"]) == tuple(args[6:9])
        assert raw["cochains"] == dims[length]
        assert raw["target_cochains"] == dims.get(length+1, 0)
        outgoing = minor(raw["outgoing"], raw["outgoing_rows"], dims[length], prime)
        assert outgoing <= dims.get(length+1, 0)
        edges[length] = max(edges.get(length, 0), outgoing)
        if raw["calculation"] == "joint":
            stacked = minor(raw["outgoing_and_Cartan"], raw["joint_rows"], dims[length], prime)
            assert stacked >= outgoing
            joint[length] = max(joint.get(length, 0), stacked)
        evidence.append(dict(kind="streamed_literal_target_functionals", length=length,
                             prime=prime, outgoing_rank_lower_bound=outgoing,
                             source=str(raw_path.relative_to(PACKAGE.parents[1])), sha256=digest(raw_path)))
        if raw["calculation"] == "joint":
            evidence[-1]["joint_rank_lower_bound"] = stacked
    closed_lower, closed_evidence = closed_class_bounds(stream_package)
    rows = []
    for length in range(1, 13):
        incoming = edges.get(length-1, 0)
        outgoing = edges.get(length, 0)
        classical_lower = closed_lower.get(length, 0)
        # The restriction of Cartan to ker(Q0) has rank at least the number
        # of explicitly closed classes with independent Cartan images.
        # Thus rank(Q0,Cartan) >= rank(Q0) + that independent count.
        constructive_joint_lower = outgoing + classical_lower
        stacked = max(outgoing, joint.get(length, 0), constructive_joint_lower)
        classical_upper = dims[length] - incoming - outgoing
        kernel_upper = dims[length] - incoming - stacked
        assert 0 <= kernel_upper <= classical_upper
        assert 0 <= classical_lower <= classical_upper
        if length >= 9:
            # Exact exterior-algebra support theorem in CARTAN_METHOD.md.
            # A stronger computed joint lower bound would contradict that
            # theorem unless it also improves the outgoing lower bound.
            edges[length] = max(edges.get(length, 0), stacked)
            outgoing = stacked
            classical_upper = kernel_upper
        rows.append(dict(length=length, cochains=dims[length],
                         incoming_rational_rank_lower_bound=incoming,
                         outgoing_rational_rank_lower_bound=outgoing,
                         joint_rational_rank_lower_bound=stacked,
                         joint_rank_lower_bound_from_explicit_cocycles=constructive_joint_lower,
                         classical_dimension_lower_bound=classical_lower,
                         classical_dimension_upper_bound=classical_upper,
                         Cartan_kernel_dimension_upper_bound=kernel_upper,
                         Cartan_zero_before_cohomology=length >= 9,
                         Cartan_injectivity_proved=kernel_upper == 0))
    exact_edges = {0, 12}
    for row in rows:
        if row["Cartan_injectivity_proved"]:
            exact_edges.add(row["length"]-1)
        if row["classical_dimension_upper_bound"] == 0:
            exact_edges.add(row["length"])
        if row["classical_dimension_lower_bound"] == row["classical_dimension_upper_bound"]:
            exact_edges.add(row["length"]-1)
            exact_edges.add(row["length"])
    for row in rows:
        length = row["length"]
        row["incoming_rank_exact"] = length-1 in exact_edges
        row["outgoing_rank_exact"] = length in exact_edges
        row["joint_rank_exact"] = row["Cartan_injectivity_proved"]
        row["classical_dimension"] = (row["classical_dimension_upper_bound"]
                                       if row["incoming_rank_exact"] and row["outgoing_rank_exact"] else None)
    prime_replays = []
    for prime in registration["primes"]:
        prime_edges, prime_joint = {0: 0, 12: 0}, {}
        for item in evidence:
            if item["prime"] != prime:
                continue
            length = item["length"]
            if "incoming_rank_lower_bound" in item:
                prime_edges[length-1] = max(prime_edges.get(length-1, 0), item["incoming_rank_lower_bound"])
            if "outgoing_rank_lower_bound" in item:
                prime_edges[length] = max(prime_edges.get(length, 0), item["outgoing_rank_lower_bound"])
            if "joint_rank_lower_bound" in item:
                prime_joint[length] = max(prime_joint.get(length, 0), item["joint_rank_lower_bound"])
        remaining = []
        for length in range(1, 13):
            outgoing = prime_edges.get(length, 0)
            stacked = max(outgoing+closed_lower.get(length, 0), prime_joint.get(length, 0))
            if length >= 9:
                prime_edges[length] = max(outgoing, stacked)
            upper = dims[length]-prime_edges.get(length-1, 0)-stacked
            assert upper >= 0
            if upper:
                remaining.append(length)
        prime_replays.append(dict(prime=prime, remaining_lengths=remaining,
                                  complete_native_rank_saturation=not remaining))
    return dict(schema="su3-wide-rational-Cartan-bounds-v2", weight=[6, 5, 1, 0, 0],
                implementation_sha256=digest(PACKAGE / "summarize_cartan.py"),
                complete_domain_sha256=digest(dimension_path), lengths=rows,
                exact_long_length_support_sha256=digest(support_path),
                whole_target_Cartan_injective=all(row["Cartan_injectivity_proved"] for row in rows),
                remaining_lengths=[row["length"] for row in rows if not row["Cartan_injectivity_proved"]],
                separately_registered_prime_replays=prime_replays,
                registered_two_prime_saturation_complete=all(item["complete_native_rank_saturation"]
                                                            for item in prime_replays),
                acceptance_scope="Rational saturation and original two-prime replay are separate flags. Full-map acceptance additionally requires the registered independent decisive review; this aggregator does not issue that acceptance.",
                validated_native_evidence=evidence, validated_literal_closed_evidence=closed_evidence,
                excluded_attempts=excluded, score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"whole_target_Cartan_injective": result["whole_target_Cartan_injective"],
                      "remaining_lengths": result["remaining_lengths"]}))
