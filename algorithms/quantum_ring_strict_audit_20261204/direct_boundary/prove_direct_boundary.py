"""Certify a projected marked correction minus archived P1 as a Q0 boundary.

The construction uses the archived formal highest-weight basis and rational
image solver.  Acceptance uses the entire canonical trace dictionary, not
only the matrix coordinates used by the solver.  --verify-only reconstructs
the saved rational trace rows and checks this identity without an image solve.
No operator or differential normalization is changed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import pickle
import sys
import time

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent


def clean(row):
    return {word: coefficient for word, coefficient in row.items() if coefficient}


def encoded(row):
    return [[word, str(coefficient)] for word, coefficient in sorted(row.items())]


def decoded(rows):
    return {
        tuple(tuple((i, j, tuple(theta)) for i, j, theta in trace) for trace in word):
        Fraction(coefficient)
        for word, coefficient in rows
    }


def compact(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def digest_bytes(data):
    return hashlib.sha256(data).hexdigest()


def digest_file(path):
    return digest_bytes(path.read_bytes())


def write(path, data):
    raw = compact(data) + b"\n"
    if path.suffix == ".gz":
        raw = gzip.compress(raw, mtime=0)
    path.write_bytes(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=AUDIT / "certificate_audit/repo")
    parser.add_argument("--direct", type=Path, default=AUDIT / "direct_marked_rows.pkl")
    parser.add_argument("--formal", type=Path, default=AUDIT / "certificate_audit/formal_rows.pkl")
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--project-highest-weight", action="store_true",
                        help="Apply the native rational extremal projector before comparison.")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    args.out.mkdir(parents=True, exist_ok=True)
    before = time.monotonic()
    for directory in sorted({str(path.parent) for path in args.repo.rglob("*.py")}):
        sys.path.append(directory)

    import formal_product_correction as formal
    import mixed_incoming as native
    from dual633_pairing import integral
    from mixed_formal import degree
    from omega_return import correction_from_archive
    from full_extremal import project
    from so8_level24_descendant import raising_images
    from trace_descent import settings

    settings()
    certificate_path = args.out / "direct_boundary.json.gz"
    if args.verify_only:
        certificate = json.loads(gzip.decompress(certificate_path.read_bytes()))
        direct = decoded(certificate["direct_marked_correction"])
        if certificate.get("highest_weight_projection"):
            raw_direct = decoded(certificate["raw_direct_marked_correction"])
            assert project(raw_direct, tuple(certificate["physical_sector"])) == direct
            assert all(not any(row.values()) for row in raising_images(direct))
        archived = decoded(certificate["archived_formal_correction"])
        primitive = decoded(certificate["boundary_primitive"])
        difference = Counter(direct)
        difference.subtract(archived)
        difference = clean(difference)
        image = native.q(primitive)
        assert image == difference, "Full rational boundary identity failed."
        assert not native.q(difference), "The saved difference is not Q0-closed."
        receipt = {
            "mode": "verify-only: no basis enumeration or image solve",
            "field": "Q",
            "identity": certificate["identity"],
            "full_trace_coefficient_comparison": True,
            "difference_terms": len(difference),
            "primitive_terms": len(primitive),
            "image_terms": len(image),
            "residual_terms": 0,
            "certificate_sha256": digest_file(certificate_path),
            "elapsed_seconds": time.monotonic() - before,
        }
        write(args.out / "replay_receipt.json", receipt)
        print(json.dumps(receipt, indent=2), flush=True)
        return

    with args.direct.open("rb") as stream:
        direct_record = pickle.load(stream)
    with args.formal.open("rb") as stream:
        formal_record = pickle.load(stream)
    assert direct_record["P0"] == formal_record["polynomial"]
    raw_direct = direct_record["P1_marked"]
    physical_sector = native.sector(formal.LOWER, 9)
    raw_raising = [sum(bool(value) for value in row.values()) for row in raising_images(raw_direct)]
    direct = project(raw_direct, physical_sector) if args.project_highest_weight else raw_direct
    if args.project_highest_weight:
        assert project(direct_record["P0"], physical_sector) == direct_record["P0"]
        assert all(not any(row.values()) for row in raising_images(direct))
        assert native.q(direct) == native.q(raw_direct)
        print("Native highest-weight projection:", len(raw_direct), "->", len(direct),
              "raw raising counts", raw_raising, flush=True)
    fresh = formal_record["correction"]
    archive_path = args.repo / "algorithms/dual_singlets_20261118/taylor_hooks/bmn_633/formal.json.gz"
    print("Reconstructing archived correction independently of cached formal row", flush=True)
    archived = correction_from_archive(archive_path)
    assert archived == fresh, "The freshly rebuilt and archived corrections differ."
    difference = Counter(direct)
    difference.subtract(archived)
    difference = clean(difference)
    assert native.q(direct) == native.q(archived)
    assert not native.q(difference)
    print("Full corrections and difference:", len(direct), len(archived), len(difference), flush=True)

    print("Enumerating formal length-eight and length-nine bases", flush=True)
    previous, centre = formal.grouped_basis(8), formal.grouped_basis(9)
    rhs = defaultdict(dict)
    for word, coefficient in difference.items():
        rhs[degree(word)][word] = coefficient
    primitive = Counter()
    block_receipts = []
    for number, label in enumerate(sorted(rhs), 1):
        assert previous[label] and centre[label]
        words = formal.coordinate_words(centre[label])
        matrix = formal.classical_matrix(previous[label], words)
        witness = formal.rank_minor(matrix)
        indices = witness["rows"]
        values = [rhs[label].get(word, 0) for word in words]
        solution, reconstruction = formal.solve_image(matrix[indices], values)
        coefficients = {indices[index]: value for index, value in solution.items()}
        block_primitive = Counter()
        for index, coefficient in coefficients.items():
            for word, value in previous[label][index].items():
                block_primitive[word] += coefficient * value
        block_primitive = clean(block_primitive)
        block_image = native.q(block_primitive)
        assert block_image == rhs[label], (label, "Full block trace dictionary mismatch")
        primitive.update(block_primitive)
        block_receipts.append({
            "trace_degrees": label,
            "source_eight": len(previous[label]),
            "centre_nine": len(centre[label]),
            "selected_coordinates": len(words),
            "incoming_minor": witness,
            "coefficients": [[index, str(value)] for index, value in sorted(coefficients.items())],
            "reconstruction": reconstruction,
            "difference_terms": len(rhs[label]),
            "primitive_terms": len(block_primitive),
            "full_trace_residual_terms": 0,
        })
        print("Boundary block", number, "/", len(rhs), "target terms", len(rhs[label]),
              "primitive terms", len(block_primitive), "rank", witness["rank"], flush=True)

    primitive = clean(primitive)
    image = native.q(primitive)
    assert image == difference, "Full rational boundary identity failed."
    primitive_integers, primitive_denominator = integral(primitive)
    difference_integers, difference_denominator = integral(difference)
    identity = ("Q0(boundary_primitive) = highest_weight(P1_marked) - P1_archived"
                if args.project_highest_weight else
                "Q0(boundary_primitive) = P1_marked - P1_archived")
    certificate = {
        "field": "Q",
        "source_commit": "9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9",
        "identity": identity,
        "highest_weight_projection": args.project_highest_weight,
        "physical_sector": physical_sector,
        "raw_direct_marked_correction": encoded(raw_direct),
        "normalization": "unchanged native Q0 and native direct marked product",
        "word_encoding": "trace tuple; letter is (n_plus,n_minus,theta_indices)",
        "direct_marked_correction": encoded(direct),
        "archived_formal_correction": encoded(archived),
        "boundary_primitive": encoded(primitive),
        "blocks": block_receipts,
    }
    write(certificate_path, certificate)
    receipt = {
        "field": "Q",
        "identity": certificate["identity"],
        "source_commit": certificate["source_commit"],
        "normalization": certificate["normalization"],
        "highest_weight_projection": args.project_highest_weight,
        "raw_direct_marked_terms": len(raw_direct),
        "raw_direct_raising_terms": raw_raising,
        "direct_marked_terms": len(direct),
        "fresh_formal_terms": len(fresh),
        "archived_formal_terms": len(archived),
        "fresh_equals_archived": fresh == archived,
        "difference_terms": len(difference),
        "difference_denominator": difference_denominator,
        "boundary_blocks": len(block_receipts),
        "primitive_terms": len(primitive),
        "primitive_denominator": primitive_denominator,
        "image_terms": len(image),
        "full_trace_coefficient_comparison": True,
        "residual_terms": 0,
        "closed_difference_residual_terms": 0,
        "direct_pickle_sha256": digest_file(args.direct),
        "fresh_formal_pickle_sha256": digest_file(args.formal),
        "archived_formal_gzip_sha256": digest_file(archive_path),
        "direct_trace_row_sha256": digest_bytes(compact(encoded(direct))),
        "archived_trace_row_sha256": digest_bytes(compact(encoded(archived))),
        "primitive_trace_row_sha256": digest_bytes(compact(encoded(primitive))),
        "certificate_sha256": digest_file(certificate_path),
        "elapsed_seconds": time.monotonic() - before,
    }
    write(args.out / "boundary_receipt.json", receipt)
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
