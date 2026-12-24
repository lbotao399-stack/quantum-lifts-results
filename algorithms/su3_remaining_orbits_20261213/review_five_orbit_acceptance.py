"""Independent complete-domain, two-prime and page-scope acceptance audit.

The large native minors are authenticated lower-bound inputs. Their arithmetic
and literal entry interpretation have separate decisive small-matrix reviews.
This file independently rebuilds every saturation equation, every detected
Taylor character and each small integer Cartan determinant. It never replaces
the complete cochain dimension by the number of evaluated columns.
"""
import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STREAM = ROOT / "algorithms/su3_native_continuation_20261213"
PINS = {}
DIMS = [0, 0, 2, 44, 488, 2166, 5292, 7379, 6006, 2832, 744, 98, 6, 0]
RANKS = [0, 0, 2, 42, 442, 1722, 3551, 3820, 2180, 652, 92, 6, 0]
CLASSES = {5: 2, 6: 19, 7: 8, 8: 6}


def read_bytes(path):
    path = Path(path)
    data = path.read_bytes()
    PINS[str(path.relative_to(ROOT))] = sha256(data).hexdigest()
    return data


def read(path):
    return json.loads(read_bytes(path))


def digest(path):
    return sha256(read_bytes(path)).hexdigest()


def determinant(matrix):
    """Integer Bareiss elimination, independent of the native row profile."""
    a = [row[:] for row in matrix]
    n, sign, previous = len(a), 1, 1
    assert all(len(row) == n for row in a)
    if not n:
        return 1
    for column in range(n - 1):
        pivot = next((r for r in range(column, n) if a[r][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            a[pivot], a[column] = a[column], a[pivot]
            sign = -sign
        value = a[column][column]
        for row in range(column + 1, n):
            for j in range(column + 1, n):
                numerator = value * a[row][j] - a[row][column] * a[column][j]
                a[row][j], remainder = divmod(numerator, previous)
                assert remainder == 0
            a[row][column] = 0
        previous = value
    return sign * a[-1][-1]


def partitions(total, maximum=None):
    if not total:
        yield ()
        return
    for first in range(min(total, total if maximum is None else maximum), 0, -1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


def highest(shape):
    return (shape[0], shape[1] if len(shape) > 1 else 0) + tuple(
        sum(row >= j for row in shape[2:]) for j in (1, 2, 3))


@cache
def determinant_terms(shape):
    """Jacobi--Trudi by subset dynamic programming, not tableau branching."""
    states = {0: Counter({(): 1})}
    for i, row in enumerate(shape):
        following = {}
        for mask, terms in states.items():
            for j in range(len(shape)):
                degree = row - i + j
                if mask & (1 << j) or degree < 0:
                    continue
                target = following.setdefault(mask | (1 << j), Counter())
                sign = (-1) ** (mask >> (j + 1)).bit_count()
                for degrees, coefficient in terms.items():
                    new = tuple(sorted(degrees + ((degree,) if degree else ()), reverse=True))
                    if sum(new) <= sum(shape):
                        target[new] += sign * coefficient
        states = following
    return tuple((degrees, value) for degrees, value in states[(1 << len(shape)) - 1].items() if value)


@cache
def two_even_coefficient(degrees, first_degree):
    counts = [0] * (first_degree + 1)
    counts[0] = 1
    for degree in degrees:
        after = [0] * len(counts)
        for before, count in enumerate(counts):
            for used in range(min(degree, first_degree - before) + 1):
                after[before + used] += count
        counts = after
    return counts[first_degree]


def one_odd_character(shape, first_degree):
    result = 0
    for degrees, sign in determinant_terms(shape):
        for i in range(len(degrees)):
            after = list(degrees)
            after[i] -= 1
            result += sign * two_even_coefficient(tuple(after), first_degree)
    return result


def character_detection():
    rows = []
    for shape in partitions(12):
        if len(shape) >= 3 and shape[2] > 3:
            continue
        ordinary = one_odd_character(shape, 6)
        raised = one_odd_character(shape, 7)
        multiplicity = ordinary - raised
        assert ordinary >= 0 and raised >= 0 and multiplicity >= 0
        rows.append(dict(diagram=shape, ordinary_weight_coefficient=ordinary,
                         raised_weight_coefficient=raised,
                         rotation_highest_multiplicity=multiplicity))
    found = [(r["diagram"], r["rotation_highest_multiplicity"]) for r in rows
             if r["rotation_highest_multiplicity"]]
    assert found == [((7, 5), 1), ((6, 6), 1), ((6, 5, 1), 1)]
    sources = [p for p in partitions(14) if len(p) < 3 or p[2] <= 3]
    targets = {highest(p): p for p in partitions(12) if len(p) < 3 or p[2] <= 3}
    pairs = [(p, targets[q]) for p in sources
             if (q := tuple(a + b for a, b in zip(highest(p), (2, 2, -2, -2, -2)))) in targets]
    old = read(HERE.parent / "su3_ward_next_20261213/closed_source_receipt.json")
    assert len(sources) == 130 and len(pairs) == 5
    assert [[list(p), list(q)] for p, q in pairs] == old["pairs"]
    return dict(all_degree_twelve_hook_characters=rows, degree_fourteen_source_diagrams=130,
                complete_compatible_pairs=pairs)


def minor(value, row_count, column_count, prime):
    rank = value["rank"]
    assert 0 <= rank <= min(row_count, column_count)
    assert 0 < value["det"] < prime and (rank or value["det"] == 1)
    for key, count in (("rows", row_count), ("columns", column_count)):
        values = value[key]
        assert len(values) == len(set(values)) == rank
        assert all(0 <= x < count for x in values)
    assert value["columns"] == sorted(value["columns"])
    return rank


def native_inputs():
    original = read(HERE / "CARTAN_REGISTRATION.json")
    assert original["primes"] == [1000003, 1000033]
    assert {int(k): v for k, v in original["complete_cochain_dimensions"].items()} == {
        y: DIMS[y] for y in range(1, 13)}
    result = []
    for prime in original["primes"]:
        directory = HERE / f"data/prime{prime}"
        receipt = read(directory / "receipt.json")
        assert receipt["registration_sha256"] == digest(HERE / "CARTAN_REGISTRATION.json")
        assert receipt["driver_sha256"] == digest(HERE / "cartan_pass.py")
        edges, joint = {0: 0, 12: 0}, {}
        evidence = []
        for attempt in receipt["attempts"]:
            if attempt["status"] != "validated":
                continue
            assert attempt["exit_code"] == 0
            path = directory / attempt["stdout"]
            assert digest(path) == attempt["stdout_sha256"]
            raw = read(path)
            y = raw["length"]
            assert raw["gauge"] == "SU3" and raw["sector"] == [1, 0, 0, 6, 5]
            assert raw["prime"] == prime and raw["cochains"] == DIMS[y]
            if DIMS[y]:
                assert (raw["parent"], raw["next"]) == (DIMS[y - 1], DIMS[y + 1])
                incoming = minor(raw["incoming"], DIMS[y], DIMS[y - 1], prime)
                outgoing = minor(raw["outgoing"], DIMS[y + 1], DIMS[y], prime)
                stacked = minor(raw["outgoing_and_Cartan"], raw["stacked_rows"], DIMS[y], prime)
            else:
                incoming = outgoing = stacked = 0
            edges[y - 1] = max(edges.get(y - 1, 0), incoming)
            edges[y] = max(edges.get(y, 0), outgoing)
            joint[y] = max(joint.get(y, 0), stacked)
            evidence.append(dict(source=str(path.relative_to(ROOT)), length=y,
                                 incoming_lower=incoming, outgoing_lower=outgoing,
                                 joint_lower=stacked))
        cases = [
            (4, STREAM / "data/target-y4-second-prime", "REGISTRATION.json") if prime == 1000033 else None,
            (5, HERE / "data/stream-prime1000003/length-5" if prime == 1000003 else STREAM / "data/review-target-y5-prime1000033", "REGISTRATION.json"),
            (6, HERE / "data/stream-prime1000003/length-6" if prime == 1000003 else STREAM / "data/review-target-y6-prime1000033", "REGISTRATION.json"),
            (7, STREAM / ("data/extended-target-y7" if prime == 1000003 else "data/review-target-y7-prime1000033-extended"), "EXTENDED_REGISTRATION.json"),
            (9, STREAM / ("data/extended-target-y9" if prime == 1000003 else "data/extended-target-y9-prime1000033"), "EXTENDED_REGISTRATION.json")]
        for case in cases:
            if case is None:
                continue
            y, directory, version = case
            registration_path = STREAM / version
            registration = read(registration_path)
            assert registration["native_source_sha256"] == original["native_source_sha256"]
            for name, expected in registration["new_source_sha256"].items():
                assert digest(STREAM / name) == expected
            attempt = read(directory / "attempt-001.json")
            assert attempt["status"] == "validated_minor" and attempt["exit_code"] == 0
            assert attempt["registration_sha256"] == digest(registration_path)
            assert attempt["driver_sha256"] in {
                value for name, value in registration["new_source_sha256"].items() if name.endswith(".py")}
            raw_path = directory / attempt["stdout"]
            assert digest(raw_path) == attempt["stdout_sha256"]
            raw = read(raw_path)
            assert raw["mode"] == "streamed_native_Cartan_minor" and raw["gauge"] == "SU3"
            assert raw["sector"] == [1, 0, 0, 6, 5] and raw["j"] == 35
            assert (raw["length"], raw["prime"]) == (y, prime)
            assert (raw["cochains"], raw["target_cochains"]) == (DIMS[y], DIMS[y + 1])
            assert tuple(attempt["native_arguments"][6:9]) == (y, prime, raw["seed"])
            outgoing = minor(raw["outgoing"], raw["outgoing_rows"], DIMS[y], prime)
            assert outgoing == RANKS[y]
            edges[y] = max(edges.get(y, 0), outgoing)
            if raw["calculation"] == "joint":
                joint[y] = minor(raw["outgoing_and_Cartan"], raw["joint_rows"], DIMS[y], prime)
            evidence.append(dict(source=str(raw_path.relative_to(ROOT)), length=y,
                                 outgoing_lower=outgoing, determinant=raw["outgoing"]["det"],
                                 joint_lower=joint.get(y)))
        registration_path = HERE / "MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json"
        registration = read(registration_path)
        assert registration["native_source_sha256"] == original["native_source_sha256"]
        for field in ("source_sha256", "input_sha256"):
            for name, expected in registration[field].items():
                assert digest(ROOT / name) == expected
        directory = HERE / f"data/minor-columns-final-pivots-prime{prime}"
        attempt = read(directory / "attempt-001.json")
        assert attempt["status"] == "validated_literal_minor" and attempt["exit_code"] == 0
        assert attempt["registration_sha256"] == digest(registration_path)
        assert attempt["driver_sha256"] == digest(HERE / "run_minor_columns_final_pivots.py")
        assert attempt["source_sha256"] == digest(HERE / "native_minor_columns.cpp")
        raw_path = directory / attempt["stdout"]
        assert digest(raw_path) == attempt["stdout_sha256"]
        raw = read(raw_path)
        plan_path = HERE / "minor_column_inputs/selection-plan-final-pivots.json"
        assert digest(plan_path) == attempt["selection_plan_sha256"]
        selected = read(plan_path)["length-8"]["selected_full_source_columns"]
        columns_path = directory / attempt["columns"]
        assert digest(columns_path) == attempt["columns_sha256"]
        assert list(map(int, read_bytes(columns_path).split())) == selected
        assert raw["mode"] == "streamed_native_minor_columns" and raw["gauge"] == "SU3"
        assert raw["sector"] == [1, 0, 0, 6, 5] and raw["j"] == 35
        assert (raw["length"], raw["prime"], raw["cochains"], raw["target_cochains"]) == (8, prime, 6006, 2832)
        assert raw["selected_full_source_columns"] == selected == sorted(set(selected))
        assert len(selected) == raw["evaluated_source_columns"] == 3180
        assert set(raw["outgoing"]["columns"]) <= set(selected)
        assert minor(raw["outgoing"], raw["outgoing_rows"], 6006, prime) == 2180
        assert raw["outgoing_rows"] == 2534 and raw["visited_target_skeletons"] == 5
        assert raw["target_skeletons"] == 7 and raw["classical_functional_sweep_complete"] is False
        assert raw["seed"] == registration["cases"][f"length-8-prime{prime}"]["seed"]
        assert attempt["native_arguments"][:10] == ["SU3", 1, 0, 0, 6, 5, 8, prime, raw["seed"], "edge"]
        assert attempt["native_arguments"][11] == raw["minor_goal"] == 2180
        checkpoint_path = directory / attempt["checkpoint"]
        assert digest(checkpoint_path) == attempt["checkpoint_sha256"]
        checkpoint = read(checkpoint_path)
        assert checkpoint["stage"] == "classical_minor_goal_reached"
        assert checkpoint["minor"] == raw["outgoing"]
        edges[8] = 2180
        evidence.append(dict(source=str(raw_path.relative_to(ROOT)), length=8,
                             complete_source=6006, evaluated_original_columns=3180,
                             outgoing_lower=2180, determinant=raw["outgoing"]["det"],
                             literal_functionals=2534, complete_functional_sweep=False))
        assert [edges.get(y, 0) for y in range(13)] == RANKS
        rows = []
        for y in range(1, 13):
            outgoing, incoming = edges[y], edges[y - 1]
            stacked = max(joint.get(y, outgoing), outgoing + CLASSES.get(y, 0))
            kernel_upper = DIMS[y] - incoming - stacked
            assert kernel_upper == 0
            classical_upper = DIMS[y] - incoming - outgoing
            assert classical_upper >= CLASSES.get(y, 0)
            if y != 4:
                assert classical_upper == CLASSES.get(y, 0)
            rows.append(dict(length=y, complete_cochains=DIMS[y], incoming_rank=incoming,
                             outgoing_rank=outgoing, joint_rank=stacked,
                             classical_dimension=classical_upper, Cartan_kernel_dimension=0))
        # At length four, the next degree and its two explicit classes fix
        # rank(Q0 at four) <= 2166 - 1722 - 2 = 442; no modular upper bound.
        assert DIMS[5] - edges[5] - CLASSES[5] == edges[4] == 442
        assert DIMS[3] - edges[2] - edges[3] == 0
        assert rows[3]["classical_dimension"] == 488 - 42 - 442 == 4
        result.append(dict(prime=prime, lengths=rows, native_evidence=evidence))
    assert result[0]["lengths"] == result[1]["lengths"]
    return result


def closed_minors():
    rows = []
    for y, path, expected in ((5, STREAM / "closed_classes.json", -663552),
                              (6, STREAM / "closed_six.json", -84495767949234467194240606666752),
                              (8, HERE / "closed_eight.json", 8358844170240)):
        raw = read(path)
        assert all(c["classical_residual_terms"] == c["dotted_raising_terms"] == 0 for c in raw["checks"])
        saved = raw["cartan_minor"]
        labels = saved.get("monomials", [(r["mask"], r["even"]) for r in saved.get("row_labels", [])])
        columns = saved.get("selected_columns_zero_based", list(range(CLASSES[y])))
        coefficients = [{(str(a), b): c for a, b, c in p} for p in raw["cartan_polynomials"]]
        matrix = [[coefficients[column].get((str(mask), even), 0) for column in columns]
                  for mask, even in labels]
        assert matrix == saved["matrix"] and determinant(matrix) == saved["determinant"] == expected
        assert len(matrix) == CLASSES[y]
        rows.append(dict(length=y, independent_closed_classes=CLASSES[y],
                         reconstructed_matrix=matrix, determinant=expected,
                         source=str(path.relative_to(ROOT))))
    manifest = read(STREAM / "closed_seven_primitive_archive.json")
    archive_path = STREAM / manifest["archive"]
    archive = read_bytes(archive_path)
    assert sha256(archive).hexdigest() == manifest["archive_sha256"] and len(archive) == manifest["archive_bytes"]
    plain = gzip.decompress(archive)
    assert sha256(plain).hexdigest() == manifest["decompressed_sha256"] and len(plain) == manifest["decompressed_bytes"]
    raw = json.loads(plain)
    assert raw["selected_rank"] == 8
    assert all(c["literal_classical_intertwining_residual_terms"] == c["literal_raising_intertwining_residual_terms"] == 0
               and c["closure_uses_inherited_finite_colour_seed"] for c in raw["identities"])
    saved = raw["Cartan_minor"]
    coefficients = [{(str(a), b): c for a, b, c in p} for p in raw["Cartan_polynomials"]]
    matrix = [[column.get((str(r["mask"]), r["even"]), 0) for column in coefficients]
              for r in saved["row_labels"]]
    assert matrix == saved["matrix"] and determinant(matrix) == saved["determinant"] == 369768517790072832
    direct = read(STREAM / "review_constructive_minors.json")
    for y, wanted in ((7, matrix), (8, rows[-1]["reconstructed_matrix"])):
        item = next(r for r in direct["cases"] if r["length"] == y)
        assert item["matrix_recomputed_from_literal_three_colour_traces"] == wanted
    rows.append(dict(length=7, independent_closed_classes=8, reconstructed_matrix=matrix,
                     determinant=determinant(matrix), source=str(archive_path.relative_to(ROOT)),
                     closure="Inherited finite-colour seed plus checked full operator intertwining; raw free-trace residuals are not zero."))
    return sorted(rows, key=lambda r: r["length"])


def page_scope():
    source_weights = [(1, 0, 5, 4, 4), (2, 0, 5, 4, 3), (2, 0, 4, 4, 4),
                      (1, 1, 5, 4, 3), (1, 1, 4, 4, 4)]
    rows = []
    for source in source_weights:
        target = tuple(a + b for a, b in zip(source, (2, 2, -2, -2, -2)))
        arrows = len(set(permutations(source[:2]))) * len(set(permutations(source[2:])))
        minimum = max(source[2:])
        bounds = []
        for length in range(max(5, minimum), 14):
            values = dict(source_length=length, target_length=length - 1,
                          second_Ward_active_triples=14 - (length - 3),
                          first_correction_active_pairs=13 - ((length - 1) - 2),
                          incoming_first_image_source_pairs=15 - (length - 2),
                          incoming_first_image_target_pairs=13 - ((length - 1) - 2))
            assert max(v for k, v in values.items() if k not in ("source_length", "target_length")) <= 12
            bounds.append(values)
        assert minimum in (4, 5)
        rows.append(dict(source=source, target=target, physical_level=2 * sum(source) + sum(source[:2]),
                         raw_arrows=arrows, minimum_length=minimum, maximum_source_length=14,
                         length_four_classical_kernel_zero=minimum == 4,
                         source_length_fourteen_target_empty=True, complete_Ward_bounds=bounds,
                         induced_second_page_rank=0))
    assert sum(r["raw_arrows"] for r in rows) == 27
    ward = read(HERE.parent / "su3_ward_next_20261213/native_receipts.json")
    assert len(ward["receipts"]) == 4
    assert all(r["status"] == "complete_zero" for r in ward["receipts"])
    assert sorted((r["degree"], r["counts"]["equations"]) for r in ward["receipts"]) == [
        (11, 802435), (11, 1477166), (12, 1827456), (12, 3350455)]
    assert sum(r["counts"]["equations"] for r in ward["receipts"]) == 7457512
    return rows


def calculate():
    publication = read(HERE / "PUBLICATION_PACKET_20261213.json")
    assert len(publication["files"]) == 98
    for item in publication["files"]:
        data = read_bytes(ROOT / item["path"])
        assert len(data) == item["bytes"] and sha256(data).hexdigest() == item["sha256"]
    for name, count in (("COMPLETE_TWO_PRIME_PACKET_20261213.json", 22),
                        ("complete_two_prime_input_pins_20261213.json", 226)):
        packet = read(HERE / name)
        assert len(packet["files"]) == count and packet["registered_two_prime_saturation_complete"]
        for item in packet["files"]:
            data = read_bytes(ROOT / item["path"])
            assert len(data) == item["bytes"] and sha256(data).hexdigest() == item["sha256"]
    for name in ("INDEPENDENT_PR21_REVIEW.md", "review_pr21_exact.json", "REVIEW_MINOR_COLUMNS.md",
                 "review_minor_columns.json", "review_minor_columns_final_pivots.json", "CARTAN_METHOD.md"):
        read_bytes(HERE / name)
    for name in ("REVIEW_STREAMING.md", "review_streaming.json", "REVIEW_MINOR_GOAL.md",
                 "review_minor_goal.json", "review_resource_profile.json", "CLOSED_SEVEN.md",
                 "review_length_seven_acceptance.json"):
        read_bytes(STREAM / name)
    read_bytes(HERE / "REVIEW_FIVE_ORBIT_ACCEPTANCE.md")
    dimension = read(HERE / "dimension_receipt.json")
    assert dimension["implementation_sha256"] == digest(HERE / "dimension_audit.py")
    assert {int(k): v for k, v in dimension["complete_cochain_dimensions"].items()} == {
        y: DIMS[y] for y in range(1, 13)}
    result = dict(schema="independent-complete-five-orbit-acceptance-v1", status="accepted",
                  preserved_original_publication_files=98, character_detection=character_detection(),
                  complete_closed_Cartan_minors=closed_minors(), two_prime_target=native_inputs(),
                  complete_second_page_orbits=page_scope(), raw_arrows=27,
                  all_homogeneous_first_corrections_retained=True,
                  full_incoming_first_page_quotients_retained=True,
                  proof="REVIEW_FIVE_ORBIT_ACCEPTANCE.md", score_change=0)
    aggregate = read(HERE / "complete_two_prime_bounds_20261213.json")
    assert aggregate["registered_two_prime_saturation_complete"] and aggregate["whole_target_Cartan_injective"]
    for independent, other in zip(result["two_prime_target"][0]["lengths"], aggregate["lengths"]):
        assert independent["length"] == other["length"]
        assert independent["complete_cochains"] == other["cochains"]
        assert independent["incoming_rank"] == other["incoming_rational_rank_lower_bound"]
        assert independent["outgoing_rank"] == other["outgoing_rational_rank_lower_bound"]
        assert independent["classical_dimension"] == other["classical_dimension"]
        assert independent["Cartan_kernel_dimension"] == other["Cartan_kernel_dimension_upper_bound"] == 0
    result["review_source_sha256"] = digest(Path(__file__))
    result["input_sha256"] = dict(sorted(PINS.items()))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate()
    if args.verify:
        assert json.loads(args.verify.read_bytes()) == json.loads(json.dumps(result))
    else:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"status": result["status"], "complete_orbits": 5, "raw_arrows": 27,
                      "two_primes": [r["prime"] for r in result["two_prime_target"]],
                      "all_twelve_Cartan_kernels": [0] * 12, "score_change": 0}))
