#!/usr/bin/env python3
"""Generate a complete native Sp Q0 complex from group and charges alone.

The CLI intentionally exposes only the already accepted Sp3 control during
generic preparation.  The Python API is charge-generic; no new Sp4 target has
been computed or supplied to this code.  The result is classical cohomology,
not a proper-product/descendant quotient or a quantum lift decision.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import inspect
import json
from pathlib import Path
import resource
import sys
import time
import traceback

from exact_linear import apply, cohomology, export_record, export_vectors, quotient_by_formal
from native_space import NativeSpace, native


def build_complex(rank, weight, length, workdir, space_factory=NativeSpace, cohomology_method="direct"):
    """Return complete formal and finite adjacent spaces and rational maps.

    Native weight order: (z_plus,z_minus,theta1,theta2,theta3).
    Matrices: target rows / source columns.  Every output vector is explicit.
    No saved dimensions, frame selections, finite identities or candidates
    enter the calculation.  The work directory must initially be empty.
    """
    assert isinstance(rank, int) and rank >= 2
    assert cohomology_method in ("direct", "identity")
    weight = tuple(weight)
    assert len(weight) == 5 and all(isinstance(x, int) and x >= 0 for x in weight)
    full_weight_space = bool(space_factory.full_weight_space)
    if not full_weight_space:
        assert weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
    assert isinstance(length, int) and length >= 2
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    assert not any(workdir.iterdir()), "A complete construction starts in an empty workspace."
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    stages = []

    def checkpoint(name, **values):
        record = {"name": name, "wall_ns_from_start": time.monotonic_ns() - wall,
                  "cpu_ns_from_start": time.process_time_ns() - cpu, **values}
        stages.append(record)
        native.save_json(workdir / "progress.json", {"stages": stages})
        print(json.dumps(record, sort_keys=True), flush=True)

    spaces = {degree_length: space_factory(rank, weight, degree_length, workdir, checkpoint)
              for degree_length in (length - 1, length, length + 1)}
    formal_maps, finite_maps, literal_images = {}, {}, {}
    for source_length in (length - 1, length):
        source, target = spaces[source_length], spaces[source_length + 1]
        images = [native.q(row) for row in source.rows]
        assert all(not native.q(image) for image in images)
        formal_map = [target.formal_coordinates(row) for row in images]
        quotient_map = [apply(target.projection, vector) for vector in formal_map]
        assert all(not apply(quotient_map, relation) for relation in source.relations)
        finite_map = [quotient_map[index] for index in source.basis_indices]
        assert all(apply(finite_map, source.projection[index]) == quotient_map[index]
                   for index in range(source.formal_dimension))
        formal_maps[source_length], finite_maps[source_length] = formal_map, finite_map
        literal_images[source_length] = images
        checkpoint("complete rational differential", source_length=source_length,
                   formal_source=source.formal_dimension, formal_target=target.formal_dimension,
                   finite_source=source.dimension, finite_target=target.dimension,
                   formal_nonzero_entries=sum(map(len, formal_map)),
                   finite_nonzero_entries=sum(map(len, finite_map)))
    centre, target = spaces[length], spaces[length + 1]
    formal_h = cohomology(formal_maps[length - 1], formal_maps[length],
                          centre.formal_dimension, target.formal_dimension)
    checkpoint("complete formal cohomology", dimension=formal_h["dimension"],
               incoming_rank=formal_h["incoming_rank"], outgoing_rank=formal_h["outgoing_rank"])
    if cohomology_method == "identity":
        from identity_cohomology import cohomology_from_spaces
        identity_result = cohomology_from_spaces(spaces[length - 1], centre, target,
            formal_maps=[formal_maps[length - 1], formal_maps[length]],
            finite_maps=[finite_maps[length - 1], finite_maps[length]], formal_h=formal_h)
        finite_h, quotient = identity_result["finite_cohomology"], identity_result["fortuity"]
    else:
        finite_h = cohomology(finite_maps[length - 1], finite_maps[length],
                              centre.dimension, target.dimension)
        quotient = quotient_by_formal(finite_h, formal_h, centre.projection)
    checkpoint("complete finite cohomology", dimension=finite_h["dimension"],
               incoming_rank=finite_h["incoming_rank"], outgoing_rank=finite_h["outgoing_rank"])
    checkpoint("complete fortuitous quotient", dimension=quotient["dimension"],
               formal_image_dimension=quotient["formal_image_dimension"])

    outputs = {}
    for degree_length, space in spaces.items():
        name = f"space_{degree_length}.json.gz"
        outputs[name] = native.save_json(workdir / name, space.export())
    outputs["differentials.json.gz"] = native.save_json(workdir / "differentials.json.gz", {
        "matrix_convention": "target rows / source columns",
        "formal": {str(k): export_vectors(value) for k, value in formal_maps.items()},
        "finite": {str(k): export_vectors(value) for k, value in finite_maps.items()},
        "literal_images": {str(k): native.export_rows(value) for k, value in literal_images.items()}})
    outputs["cohomology.json.gz"] = native.save_json(workdir / "cohomology.json.gz", {
        "formal": export_record(formal_h), "finite": export_record(finite_h),
        "fortuity": export_record(quotient),
        "native_cohomology_representatives": native.export_rows([
            native.combine(centre.finite_rows, vector) for vector in finite_h["representatives"]]),
        "native_fortuitous_representatives": native.export_rows([
            native.combine(centre.finite_rows, vector) for vector in quotient["representatives"]])})
    source_paths = [Path(__file__), Path(__file__).with_name("exact_linear.py"),
                    Path(__file__).with_name("native_space.py"),
                    Path(__file__).with_name("classical_verify.py"),
                    Path(inspect.getfile(space_factory)),
                    Path(native.__file__).with_name("sp3_blocks.py"),
                    Path(native.__file__).with_name("sp3_verify.py")]
    if cohomology_method == "identity":
        source_paths.append(Path(__file__).with_name("identity_cohomology.py"))
    source_paths = sorted({path.resolve() for path in source_paths})
    source_inputs = native.source_inputs() + [{"path": str(path.resolve().relative_to(native.ROOT)),
        "sha256": native.sha256(path), "bytes": path.stat().st_size} for path in source_paths]
    receipt = {"passed": True, "group": "Sp", "rank": rank, "weight": weight,
        "length": length, "all_adjacent_lengths": sorted(spaces),
        "formal_dimensions": {k: space.formal_dimension for k, space in spaces.items()},
        "finite_dimensions": {k: space.dimension for k, space in spaces.items()},
        "all_relation_dimensions": {k: len(space.relations) for k, space in spaces.items()},
        "formal_cohomology_dimension": formal_h["dimension"],
        "finite_cohomology_dimension": finite_h["dimension"],
        "formal_image_dimension": quotient["formal_image_dimension"],
        "fortuitous_quotient_dimension": quotient["dimension"],
        "all_homogeneous_classical_cycles_retained": True,
        "stable_acyclicity_assumed": False, "no_archived_target_inputs": True,
        "proper_product_or_descendant_claim": False, "quantum_lift_claim": False,
        "source_only_inputs": source_inputs, "output_sha256": outputs, "stages": stages,
        "full_weight_space": full_weight_space,
        "cohomology_method": cohomology_method,
        "wall_ns": time.monotonic_ns() - wall, "process_cpu_ns": time.process_time_ns() - cpu,
        "ru_maxrss_kib_not_aggregate": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "scope": "Generic preparation; only the already accepted Sp3 control is validated. No new scientific score."}
    native.save_json(workdir / "receipt.json", receipt)
    return {"receipt": receipt, "spaces": spaces, "formal_maps": formal_maps,
            "finite_maps": finite_maps, "formal_cohomology": formal_h,
            "finite_cohomology": finite_h, "fortuity": quotient}


def run_complete(rank, weight, length, workdir, space_factory=NativeSpace, cohomology_method="direct"):
    result = build_complex(rank, weight, length, workdir, space_factory=space_factory,
                           cohomology_method=cohomology_method)
    from classical_verify import verify
    result["verification"] = verify(workdir)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", choices=["accepted-sp3"], required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--cohomology-method", choices=["direct", "identity"], default="direct")
    arguments = parser.parse_args()
    try:
        result = run_complete(3, (3, 3, 5, 0, 0), 9, arguments.workdir,
                              cohomology_method=arguments.cohomology_method)
        print(json.dumps({"passed": True, "receipt": str(arguments.workdir / "receipt.json"),
                          "fortuitous_quotient_dimension": result["fortuity"]["dimension"]}), flush=True)
    except Exception:
        arguments.workdir.mkdir(parents=True, exist_ok=True)
        native.save_json(arguments.workdir / "failure.json", {
            "passed": False, "traceback": traceback.format_exc()})
        raise
