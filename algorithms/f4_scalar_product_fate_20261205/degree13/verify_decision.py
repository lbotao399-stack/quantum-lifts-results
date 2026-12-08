"""Verify the full native action, its rational primitive and the independent replay receipts."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify_native import determinant


def read_gzip(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(folder, actual_file, trace_file=None, graphs=(), trace_action_file=None):
    basis_path = folder / "source-basis.json.gz"
    action_path = folder / "action.json.gz"
    basis = read_gzip(basis_path)
    action = read_gzip(action_path)
    decision = read_gzip(folder / "decision.json.gz")
    actual = read_gzip(actual_file)
    rows = action["row_numerators"]
    dens = action["row_denominators"]
    seeds = action["point_seeds"]
    degree = [4, 3, 3, 3]
    if (action["shape"] != degree or action["basis_sha256"] != digest(basis_path)
            or seeds != actual["point_seeds"] or len(set(seeds)) != 180
            or len(rows) != 999 or len(dens) != 999 or any(len(row) != 180 for row in rows)):
        raise ArithmeticError("Wrong native scalar space or incomplete differential")
    target = actual["rows"][actual["shapes"].index(degree)]
    if action["actual"] != target or len(target) != 180:
        raise ArithmeticError("Stored target differs from the original Albert scalar")
    scalar_frame = read_gzip(HERE / "scalar-frame.json.gz")
    if (actual["shapes"] != scalar_frame["actual_shapes"] or seeds != scalar_frame["point_seeds"]
            or [[v % 1009 for v in row] for row in actual["rows"]] != scalar_frame["actual_rows"]):
        raise ArithmeticError("An integer scalar disagrees with its original native evaluations")
    if dens != [{0: 1, 3: 27, 4: 81}[recipe["width"]] for recipe in basis["recipes"]]:
        raise ArithmeticError("Incorrect original tensor denominator")
    pivots = decision["independent_source_rows"]
    cols = decision["image_minor_columns"]
    if (len(set(pivots)) != 174 or len(pivots) != 174 or len(set(cols)) != 174
            or len(cols) != 174 or min(pivots) < 0 or max(pivots) >= 999
            or min(cols) < 0 or max(cols) >= 180):
        raise ArithmeticError("Incorrect image minor indices")
    minor = [[rows[i][j] * pow(dens[i], -1, 1009) % 1009 for j in cols] for i in pivots]
    if determinant(minor, 1009) != decision["native_image_minor"] or decision["native_image_minor"] != 724:
        raise ArithmeticError("The native 174-row image minor failed")
    coefficients = {}
    for i, n, d in decision["primitive"]:
        if i not in pivots or i in coefficients or d <= 0:
            raise ArithmeticError("Invalid rational primitive")
        coefficients[i] = Fraction(n, d * dens[i])
    scale = lcm(*(v.denominator for v in coefficients.values()))
    integers = [(i, int(scale * v)) for i, v in coefficients.items()]
    for j, value in enumerate(target):
        if sum(c * rows[i][j] for i, c in integers) != scale * value:
            raise ArithmeticError(("The rational primitive has a nonzero residual", j))
    result = {
        "source_basis_sha256": digest(basis_path), "action_sha256": digest(action_path),
        "decision_sha256": digest(folder / "decision.json.gz"), "actual_sha256": digest(actual_file),
        "source_dimension": 999, "scalar_dimension": 174, "native_image_det_mod_1009": 724,
        "actual_primitive_residuals_checked": 180, "image_rank": 174,
        "source_kernel_dimension": 825, "scalar_cohomology_dimension": 0,
    }
    if trace_file is None:
        return result
    trace = json.loads(trace_file.read_bytes())
    raw = gzip.decompress((folder / "source-minor.u16.gz").read_bytes())
    source_hash = sha256(raw).hexdigest()
    trace_action_file = trace_action_file or action_path
    if (trace["inputs"] != [source_hash, digest(trace_action_file)] or source_hash != basis["source_minor_sha256"]
            or len(raw) != 2 * 999**2):
        raise ArithmeticError("Independent ordered traces used different inputs")
    trace_ids = {i for i, recipe in enumerate(basis["recipes"]) if recipe["width"] == 0}
    if trace_action_file != action_path:
        block = read_gzip(trace_action_file)
        if (block["point_seeds"] != seeds or block["source_count"] != len(trace_ids)
                or block["rows"] != [rows[i] for i in sorted(trace_ids)]):
            raise ArithmeticError("The archived trace-only input differs from the assembled action")
    if (trace["groups"], trace["source_entries"], trace["action_entries"]) != (
            41, len(trace_ids) * 999, len(trace_ids) * len(seeds)):
        raise ArithmeticError("Independent ordered trace replay is incomplete")
    covered = set(trace_ids)
    source_count, action_count = trace["source_entries"], trace["action_entries"]
    hashes = []
    for path in graphs:
        packet = read_gzip(path)
        ids = packet["ids"]
        if (not ids or packet["basis_sha256"] != digest(basis_path) or packet["point_seeds"] != seeds
                or len(ids) != len(set(ids)) or set(ids) & covered or min(ids) < 0 or max(ids) >= 999
                or packet["minor_entries"] != len(ids) * 999 or len(packet["rows"]) != len(ids)):
            raise ArithmeticError("Overlapping, incomplete or unauthenticated graph replay")
        for i, row in zip(ids, packet["rows"]):
            if row != rows[i] or dens[i] != packet["denominator"]:
                raise ArithmeticError(("Rational graph differential differs", i))
        source_count += packet["minor_entries"]
        action_count += len(ids) * len(seeds)
        hashes.append(digest(path))
        covered.update(ids)
    if covered != set(range(999)) or (source_count, action_count) != (998001, 179820):
        raise ArithmeticError("Independent reconstruction does not cover the full space")
    result.update(trace_receipt=trace, trace_receipt_sha256=digest(trace_file), graph_receipt_sha256=sorted(hashes),
                  independent_source_entries=source_count, independent_action_entries=action_count)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--actual", type=Path, default=HERE / "data/actual.json.gz")
    parser.add_argument("--traces", type=Path)
    parser.add_argument("--trace-action", type=Path, help="Original trace-only input, if used for this replay")
    parser.add_argument("--graph", type=Path, action="append", default=[])
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    if bool(args.traces) != bool(args.graph) or (args.write and not args.traces):
        parser.error("Saving a full reconstruction requires the trace and all graph receipts")
    result = verify(args.data, args.actual, args.traces, args.graph, args.trace_action)
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    else:
        saved = json.loads((args.data / "independent.json").read_bytes())
        provenance = {"trace_receipt", "trace_receipt_sha256", "graph_receipt_sha256"}
        if any(saved.get(k) != v for k, v in result.items() if k not in provenance):
            raise ArithmeticError("The independent decision receipt changed")
    print(json.dumps(result))
