"""Autonomously construct the registered complete Sp3 fortuitous quotient."""
import argparse
import gzip
import hashlib
import json
import math
import pickle
import resource
import subprocess
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import fmpq, fmpq_mat, fmpz, fmpz_mat, nmod_mat

from bootstrap import materialize
from native import (BASE_PRIME, all_kernel_rows, characters, clear, combine,
                    coordinates, finite_frame, highest_weights, initialize,
                    kernel_row, minor, rational_reconstruction, sparse_matrix)

HERE = Path(__file__).resolve().parent


def log(event, **values):
    print(json.dumps(dict(event=event, **values)), flush=True)


def dump(path, data):
    raw = (json.dumps(data, separators=(",", ":")) + "\n").encode()
    path.write_bytes(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)


def save(work, name, value):
    (work / (name + ".pkl")).write_bytes(pickle.dumps(value, protocol=5))


def load(work, name):
    return pickle.loads((work / (name + ".pkl")).read_bytes())


def build(args, registration):
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    assert not any(work.iterdir()), "Start construction in a fresh directory."
    started = time.monotonic_ns()
    code = materialize(args.repo, work)
    m, content_patterns, multiplicity_parts = initialize(code)
    weight, length, rank = tuple(registration["native_weight"]), registration["length"], registration["rank"]
    dimensions, spaces, images = {}, {}, {}
    for y in range(length - 1, length + 2):
        dimensions[y] = characters(weight, y, rank, content_patterns, multiplicity_parts)
        by_degree = highest_weights(m, weight, y)
        assert len(by_degree) == 1 and set(by_degree) == set(dimensions[y])
        spaces[y] = next(iter(by_degree.values()))
        images[y] = [m.q(row) for row in spaces[y]]
        assert all(not m.q(row) for row in images[y])
        log("enumerated", length=y, formal=len(spaces[y]), finite_characters=dimensions[y],
            terms=sum(map(len, spaces[y])), image_terms=sum(map(len, images[y])),
            elapsed_ns=time.monotonic_ns() - started)
    save(work, "spaces", dict(spaces=spaces, images=images, dimensions=dimensions))
    stable_minors = {}
    for y in (length - 1, length):
        matrix, words = sparse_matrix(images[y])
        stable_minors[y] = minor(m, matrix.toarray())
        log("stable_rank_lower_bound", length=y, rank=stable_minors[y]["rank"],
            dimensions=matrix.shape, elapsed_ns=time.monotonic_ns() - started)
    assert stable_minors[length - 1]["rank"] + stable_minors[length]["rank"] == len(spaces[length])
    library = m.library(work, 2 * rank, BASE_PRIME)
    frames, evaluations, alphabets = {}, {}, {}
    for y in range(length - 1, length + 2):
        degree, dimension = next(iter(dimensions[y].items()))
        alphabets[y] = sorted({letter for content in m.contents(weight, y) for letter in content})
        evaluations[y], frames[y] = finite_frame(m, spaces[y], dimension, degree, alphabets[y], rank,
                                                 library, registration["seed"] + 4099 * y)
        log("complete_finite_frame", length=y, dimension=dimension, determinant=frames[y]["determinant_mod_prime"],
            elapsed_ns=time.monotonic_ns() - started)
    finite_maps, finite_minors = {}, {}
    for y in (length - 1, length):
        frame = frames[y + 1]
        finite_maps[y] = coordinates(m, images[y], frame["degree"], alphabets[y + 1], frame["samples"],
                                      rank, library, BASE_PRIME)
        finite_minors[y] = minor(m, finite_maps[y])
        log("complete_native_map", length=y, shape=finite_maps[y].shape, rank_lower_bound=finite_minors[y]["rank"],
            elapsed_ns=time.monotonic_ns() - started)
    saved = dict(registration=registration, stable_minors=stable_minors, frames=frames,
                 alphabets=alphabets, evaluations=evaluations, finite_maps=finite_maps,
                 finite_minors=finite_minors, build_wall_ns=time.monotonic_ns() - started)
    save(work, "build", saved)
    log("build_complete", elapsed_ns=saved["build_wall_ns"])


def reconstruct_relations(m, work, data, space):
    y = data["registration"]["length"]
    evaluation = data["evaluations"][y]
    basis = data["frames"][y]["minor_rows"]
    free = sorted(set(range(len(evaluation))) - set(basis))
    square = nmod_mat(evaluation[basis].T.tolist(), BASE_PRIME)
    solution = square.solve(nmod_mat(evaluation[free].T.tolist(), BASE_PRIME))
    solution_rows = solution.transpose().tolist()
    relations, polynomials, integer_polynomials, denominators = [], [], [], []
    cache = {}
    for j, index in enumerate(free):
        row = {index: Fraction(1)}
        for k, coefficient in enumerate(solution_rows[j]):
            value = int(-coefficient) % BASE_PRIME
            if value:
                if value not in cache:
                    cache[value] = rational_reconstruction(value, BASE_PRIME)
                row[basis[k]] = cache[value]
        polynomial = combine(space, row)
        integer, denominator = clear(polynomial)
        relations.append(row)
        polynomials.append(polynomial)
        integer_polynomials.append(integer)
        denominators.append(denominator)
    assert all(row.get(j, 0) == int(i == k) for i, row in enumerate(relations) for k, j in enumerate(free))
    save(work, "relations", dict(coefficients=relations, polynomials=polynomials,
                                 integer_polynomials=integer_polynomials, denominators=denominators, free=free))
    return load(work, "relations")


def next_prime(previous):
    value = previous + 2
    while not fmpz(value).is_prime():
        value += 2
    return value


def certify_zero(m, work, data, rows, y, label, reject_candidate=False):
    """Prove exact zeros at a character-injective integral frame by bounded CRT."""
    if not rows:
        return dict(label=label, zero_polynomials=0)
    rank = data["registration"]["rank"]
    frame = data["frames"][y]
    degree = frame["degree"]
    assert all(len_word == y and fermions == degree for row in rows for word in row
               for len_word, fermions in [(sum(map(len, word)), m.nferm(word))])
    maximum_l1 = max(sum(abs(int(c)) for c in row.values()) for row in rows)
    word_bound = math.factorial(degree) * (4 * rank) ** y
    bound = maximum_l1 * word_bound
    modulus, prime, checks = 1, BASE_PRIME, []
    while modulus <= 2 * bound:
        m.P = prime
        library = m.library(work, 2 * rank, prime)
        values = coordinates(m, rows, degree, data["alphabets"][y], frame["samples"], rank, library, prime)
        if np.any(values) and reject_candidate:
            log("reconstruction_candidate_rejected", label=label, prime=prime)
            m.P = BASE_PRIME
            return None
        assert not np.any(values), (label, prime, "candidate is not an exact zero")
        modulus *= prime
        checks.append(dict(prime=prime, zero_coordinates=int(values.size)))
        log("bounded_crt_zero", label=label, prime=prime, coordinates=int(values.size),
            accumulated_modulus=str(modulus), required_greater_than=str(2 * bound))
        prime = next_prime(prime)
    m.P = BASE_PRIME
    return dict(label=label, zero_polynomials=len(rows), complete_frame_dimension=frame["character_dimension"],
                frame_injective_determinant=frame["determinant_mod_prime"],
                maximum_integer_polynomial_l1=maximum_l1, word_absolute_bound=word_bound,
                absolute_evaluation_bound=bound, crt_modulus=modulus, checks=checks)


def extract(args):
    work = args.work
    started = time.monotonic_ns()
    m, _, _ = initialize(work / "code")
    data, native = load(work, "build"), load(work, "spaces")
    registration = data["registration"]
    length, rank = registration["length"], registration["rank"]
    centre, outgoing = native["spaces"][length], native["images"][length]
    relations = reconstruct_relations(m, work, data, centre)
    log("reconstructed_source_relations", count=len(relations["coefficients"]), elapsed_ns=time.monotonic_ns() - started)
    relation_proof = certify_zero(m, work, data, relations["integer_polynomials"], length, "all source finite relations")
    dump(work / "relation_proof.json", relation_proof)
    q, words = sparse_matrix(outgoing)
    relation_image_rows = [m.q(row) for row in relations["integer_polynomials"]]
    relation_images, _ = sparse_matrix(relation_image_rows, words)
    relation_image_array = relation_images.toarray()
    relation_minor = minor(m, relation_image_array)
    relation_rank_exact = int(fmpz_mat(relation_image_array.tolist()).rank())
    assert relation_rank_exact == relation_minor["rank"]
    image_generators = data["stable_minors"][length]["rows"]
    image_columns = data["stable_minors"][length]["columns"]
    finite = nmod_mat(data["finite_maps"][length][image_generators].T.tolist(), BASE_PRIME)
    kernels, pivots, free = all_kernel_rows(finite)
    q_square = nmod_mat(q[np.ix_(image_generators, image_columns)].toarray().tolist(), BASE_PRIME)
    kernel_images = nmod_mat(kernels, BASE_PRIME) * q_square
    relation_projection = nmod_mat(relation_image_array[:, image_columns].tolist(), BASE_PRIME)
    stacked = nmod_mat(relation_projection.tolist() + kernel_images.tolist(), BASE_PRIME)
    independent = m.pivotcols(stacked.transpose())
    novel = [j - len(relation_image_rows) for j in independent if j >= len(relation_image_rows)]
    assert novel, "No fortuitous quotient class in the complete native solve."
    # The whole quotient is extracted. This panel's independently computed
    # quotient dimension is used only now, never as a source input.
    assert len(novel) == 1
    kernel_index = novel[0]
    free_column = free[kernel_index]
    residues = [int(v) for v in kernels[kernel_index]]
    modulus, prime = BASE_PRIME, BASE_PRIME
    coefficient_records = [dict(prime=prime, free_variable=free_column)]
    while True:
        if len(coefficient_records) >= 3:
            try:
                coefficients = {image_generators[i]: rational_reconstruction(value, modulus)
                                for i, value in enumerate(residues) if value}
            except ValueError:
                log("rational_reconstruction_requires_more_primes", primes=len(coefficient_records))
            else:
                cycle = combine(centre, coefficients)
                integer_cycle, denominator = clear(cycle)
                defect_integer = m.q(integer_cycle)
                closure_proof = certify_zero(m, work, data, [defect_integer], length + 1,
                                            "autonomously extracted cycle closure", reject_candidate=True)
                if closure_proof is not None:
                    break
        if len(coefficient_records) >= 8:
            raise RuntimeError("Exact reconstruction is unfinished after eight primes; no result is claimed.")
        prime = next_prime(prime)
        m.P = prime
        library = m.library(work, 2 * rank, prime)
        frame = data["frames"][length + 1]
        values = coordinates(m, [outgoing[i] for i in image_generators], frame["degree"],
                             data["alphabets"][length + 1], frame["samples"], rank, library, prime)
        vector, _ = kernel_row(nmod_mat(values.T.tolist(), prime), free_column, pivots)
        inverse = pow(modulus, -1, prime)
        residues = [old + modulus * ((new - old) * inverse % prime) for old, new in zip(residues, vector)]
        modulus *= prime
        coefficient_records.append(dict(prime=prime, free_variable=free_column))
        log("cycle_coefficient_reconstruction", prime=prime, accumulated_modulus=str(modulus))
    m.P = BASE_PRIME
    dump(work / "closure_proof.json", closure_proof)
    defect_vector = [defect_integer.get(word, 0) for word in words]
    selected_images = relation_minor["rows"]
    augmented = [relation_image_array[i].tolist() for i in selected_images] + [defect_vector]
    dual_columns = m.pivotcols(nmod_mat(augmented, BASE_PRIME))
    assert len(dual_columns) == len(selected_images) + 1
    exact = fmpq_mat([[row[j] for j in dual_columns] for row in augmented])
    rhs = fmpq_mat(len(dual_columns), 1)
    rhs[len(dual_columns) - 1, 0] = denominator
    solution = exact.solve(rhs)
    detector = {words[j]: Fraction(str(solution[i, 0])) for i, j in enumerate(dual_columns) if solution[i, 0]}
    score = lambda row: sum(coefficient * row.get(word, 0) for word, coefficient in detector.items())
    assert all(score(row) == 0 for row in relation_image_rows)
    assert score(defect_integer) == denominator
    finite_dimension = data["frames"][length]["character_dimension"]
    incoming_rank = data["finite_minors"][length - 1]["rank"]
    outgoing_rank = data["finite_minors"][length]["rank"]
    assert incoming_rank + outgoing_rank + len(novel) == finite_dimension
    stable_rank = data["stable_minors"][length]["rank"]
    assert stable_rank - relation_rank_exact - outgoing_rank == len(novel)
    source_functional = [score(row) for row in outgoing]
    assert all(sum(coefficient * source_functional[i] for i, coefficient in row.items()) == 0
               for row in relations["coefficients"])
    assert all(score(m.q(row)) == 0 for row in native["images"][length - 1])
    result = dict(passed=True, group="Sp(3)=USp(6)", native_weight=registration["native_weight"], length=length,
                  field="Q", imported_answer_data=False,
                  formal_dimensions={str(y): len(rows) for y, rows in native["spaces"].items()},
                  finite_dimensions={str(y): frame["character_dimension"] for y, frame in data["frames"].items()},
                  stable_incoming_rank=data["stable_minors"][length - 1]["rank"], stable_outgoing_rank=stable_rank,
                  stable_cohomology_dimension=0, complete_source_relation_dimension=len(relations["coefficients"]),
                  source_relation_image_rank=relation_rank_exact,
                  finite_incoming_rank=incoming_rank, finite_outgoing_rank=outgoing_rank,
                  finite_classical_cohomology_dimension=len(novel), complete_fortuitous_quotient_dimension=len(novel),
                  monotone_image_dimension=0, cycle_basis_coefficients=len(coefficients), cycle_terms=len(cycle),
                  derivative_terms=len(defect_integer), detector_terms=len(detector), detector_pairing="1",
                  cycle_free_variable=free_column, cycle_coefficient_moduli=coefficient_records,
                  cycle_coefficient_reconstruction_modulus=modulus,
                  source_relations_proof=relation_proof, cycle_closure_proof=closure_proof,
                  exact_relation_annihilation_equations=len(relations["coefficients"]),
                  exact_boundary_annihilation_equations=len(native["images"][length - 1]),
                  all_homogeneous_classical_directions_included=True,
                  build_wall_ns=data["build_wall_ns"], extraction_wall_ns=time.monotonic_ns() - started,
                  scope=registration["claims"])
    payload = dict(cycle_basis_coefficients=[[i, str(c)] for i, c in sorted(coefficients.items())],
                   cycle=[[str(c), m.encode(word)] for word, c in sorted(cycle.items())],
                   detector=[[str(c), m.encode(word)] for word, c in sorted(detector.items())],
                   source_functional=[[i, str(c)] for i, c in enumerate(source_functional) if c],
                   source_relations=[[[i, str(c)] for i, c in sorted(row.items())] for row in relations["coefficients"]])
    save(work, "extracted", dict(result=result, payload=payload, cycle=cycle, detector=detector,
                                  coefficients=coefficients, relation_minor=relation_minor))
    dump(work / "certificate.json.gz", payload)
    dictionary = sorted({word for group in (native["spaces"], native["images"])
                         for rows in group.values() for row in rows for word in row})
    ids = {word: i for i, word in enumerate(dictionary)}
    explicit = dict(dictionary=[m.encode(word) for word in dictionary],
                    spaces={str(y): [[[ids[word], int(c)] for word, c in sorted(row.items())] for row in rows]
                            for y, rows in native["spaces"].items()},
                    images={str(y): [[[ids[word], int(c)] for word, c in sorted(row.items())] for row in rows]
                            for y, rows in native["images"].items()},
                    character_dimensions=native["dimensions"])
    dump(work / "spaces.json.gz", explicit)
    dump(work / "frames.json.gz", dict(frames=data["frames"], alphabets=data["alphabets"],
                                       rank=rank, generator_base_prime=BASE_PRIME))
    dump(work / "rank_certificates.json", dict(stable=data["stable_minors"], finite=data["finite_minors"],
                                               source_relation_image=relation_minor))
    dump(work / "result.json", result)
    log("exact_quotient_extracted", result=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--stage", choices=("build", "extract", "all"), default="all")
    parser.add_argument("--group", default="Sp3")
    parser.add_argument("--charges", default="[3,3,5,0,0]", help="Native dotted-plus, dotted-minus, theta1,theta2,theta3.")
    parser.add_argument("--output", default="fortuitous_quotient")
    args = parser.parse_args()
    args.repo, args.work = args.repo.resolve(), args.work.resolve()
    assert __debug__
    registration = json.loads((HERE / "REGISTER.json").read_text())
    assert args.group == "Sp3" and json.loads(args.charges) == registration["native_weight"]
    assert args.output == "fortuitous_quotient"
    started = time.monotonic_ns()
    source_hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                     for path in HERE.iterdir() if path.suffix in (".py", ".json")}
    if args.stage in ("build", "all"):
        build(args, registration)
    if args.stage in ("extract", "all"):
        extract(args)
        subprocess.run([sys.executable, "-B", str(HERE / "independent.py"), str(args.work)], check=True)
        review = json.loads((args.work / "independent_receipt.json").read_text())
        assert review["passed"]
        after = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                 for path in HERE.iterdir() if path.suffix in (".py", ".json")}
        assert after == source_hashes, "Solver source changed during execution."
        usage, children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
        receipt = dict(passed=True, stage=args.stage, fresh_construction=args.stage == "all",
                       input_contract=dict(group=args.group, charges=json.loads(args.charges), output=args.output),
                       solver_source_sha256=source_hashes, imported_scientific_answer_data=False,
                       wall_ns=time.monotonic_ns() - started,
                       self_and_children_cpu_seconds=usage.ru_utime + usage.ru_stime + children.ru_utime + children.ru_stime,
                       self_peak_rss_KiB=usage.ru_maxrss,
                       memory_note="Self-process RSS only; no B04/B05 memory comparison is claimed.",
                       artifacts={name: hashlib.sha256((args.work / name).read_bytes()).hexdigest() for name in
                                  ("source_manifest.json", "result.json", "certificate.json.gz", "spaces.json.gz",
                                   "frames.json.gz", "rank_certificates.json", "independent_receipt.json")})
        dump(args.work / "execution_receipt.json", receipt)
        log("complete_independently_verified_solver", receipt=receipt)


if __name__ == "__main__":
    main()
