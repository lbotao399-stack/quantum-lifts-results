"""Complete Sp highest-weight cochains at arbitrary native weight and length.

Finite colour is imposed by a complete rational kernel of a dimension-
saturated native frame.  All fermion degrees and all jet/type blocks remain
present.  There is no acyclicity, known-candidate, or stable-rank shortcut.
"""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
import math
from pathlib import Path
import sys

import numpy as np
from flint import fmpz, nmod_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "native_solver_20261204"))
import sp3_native as native
import sp3_blocks as blocks
import runtime_frame

from exact_linear import ExactSpan, add_scaled, apply, export_vectors

BASE_PRIME = 1000003


def frame_library(workdir, colours, prime):
    """Runtime-only in strict mode; legacy compilation is explicit fallback."""
    config = runtime_frame.configuration()
    if config is not None:
        return runtime_frame.RuntimeFrame(colours, prime, config)
    return native.library(workdir, colours, prime)


def frame_backend_information():
    information = runtime_frame.information()
    if information is not None:
        return information
    return {"kind": "legacy per-colour per-modulus build",
            "source_sha256": native.sha256(native.RT / "trace_frame_bmn_rank_threadsafe_v1.cpp"),
            "task_time_compilation": True}


def verify_frame_backend(record):
    if record is None:
        return  # Historical direct/LES packets predate the dispatch metadata.
    current = frame_backend_information()
    assert record["kind"] == current["kind"]
    if record["kind"] == "generic runtime colour and modulus":
        for key in ("runtime_abi", "library_sha256", "build_manifest_sha256",
                    "source_sha256", "wrapper_sha256", "target_specific_inputs"):
            assert record[key] == current[key]
        assert record["task_time_compilation"] is False
    else:
        assert record["source_sha256"] == current["source_sha256"]


def primes():
    prime = BASE_PRIME
    while True:
        if fmpz(prime).is_prime():
            yield prime
        prime += 2


def key_of(word):
    return native.nferm(word), blocks.skeleton(word)


def evaluate(rows, frame, prime, workdir, controls=False):
    lib = frame_library(workdir, 2 * frame["rank"], prime)
    allowed = {(block["degree"], tuple(tuple(pair) for pair in block["skeleton"]))
               for block in frame["blocks"]}
    assert all(key_of(word) in allowed for row in rows for word in row)
    pieces = []
    for block in frame["blocks"]:
        if not block["dimension"]:
            continue
        key = block["degree"], tuple(tuple(pair) for pair in block["skeleton"])
        selected = [{word: coefficient for word, coefficient in row.items()
                     if key_of(word) == key} for row in rows]
        alphabet = [(a, b, tuple(theta)) for a, b, theta in block["alphabet"]]
        pieces.append(native.evaluate(selected, block["degree"], alphabet, block["samples"],
                                      frame["rank"], prime, lib, controls=controls))
    return np.column_stack(pieces) if pieces else np.zeros((len(rows), 0), np.int64)


def complete_frame(rows, rank, weight, length, workdir, seed):
    dimensions = blocks.dimensions(weight, length, rank, native)
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        keys = {key_of(word) for word in row}
        assert len(keys) == 1
        groups[next(iter(keys))].append(index)
    assert all(value == 0 or any(key[1] == skeleton for key in groups)
               for skeleton, value in dimensions.items())
    assert all(key[1] in dimensions for key in groups)
    character = native.dimensions(weight, length, rank)
    dimension = sum(character.values())
    assert dimension == sum(dimensions.values())
    table = np.zeros((len(rows), dimension), np.int64)
    lib = frame_library(workdir, 2 * rank, BASE_PRIME)
    records, basis, offset, by_degree = [], [], 0, defaultdict(int)
    for index, ((degree, skeleton), source_indices) in enumerate(sorted(groups.items())):
        dim = dimensions[skeleton]
        by_degree[degree] += dim
        if dim:
            polynomials = [rows[i] for i in source_indices]
            alphabet = sorted({letter for row in polynomials for word in row
                               for trace in word for letter in trace})
            values, block = native.character_frame(polynomials, dim, degree, alphabet,
                                                    rank, BASE_PRIME, lib, seed + 104729 * index)
            table[np.ix_(source_indices, range(offset, offset + dim))] = values
            basis.extend(source_indices[i] for i in block["minor_rows"])
        else:
            block = {"rank": rank, "degree": degree, "dimension": 0,
                     "formal_rows": len(source_indices), "minor_rows": [], "determinant": 1,
                     "prime": BASE_PRIME, "samples": [], "alphabet": []}
        block.update(skeleton=skeleton, source_indices=source_indices, coordinate_offset=offset)
        records.append(block)
        offset += dim
    assert {k: v for k, v in by_degree.items() if v} == character
    assert offset == dimension and len(basis) == dimension
    determinant = math.prod(block["determinant"] for block in records) % BASE_PRIME
    assert determinant
    return table, {"rank": rank, "weight": weight, "length": length,
                   "dimension": dimension, "formal_rows": len(rows), "minor_rows": basis,
                   "prime": BASE_PRIME, "determinant": determinant, "blocks": records,
                   "character_by_fermion_degree": character,
                   "all_multigradings_retained": True}


def relation_residues(table, frame, prime):
    basis = frame["minor_rows"]
    free = sorted(set(range(len(table))) - set(basis))
    position = {index: j for j, index in enumerate(free)}
    residues = np.zeros((len(free), len(table)), np.int64)
    residues[np.arange(len(free)), free] = 1
    for block in frame["blocks"]:
        source = block["source_indices"]
        block_basis = [source[i] for i in block["minor_rows"]]
        block_free = sorted(set(source) - set(block_basis))
        if not block["dimension"] or not block_free:
            continue
        columns = list(range(block["coordinate_offset"],
                             block["coordinate_offset"] + block["dimension"]))
        square = nmod_mat(table[np.ix_(block_basis, columns)].T.tolist(), prime)
        rhs = nmod_mat(table[np.ix_(block_free, columns)].T.tolist(), prime)
        solved = np.asarray(square.solve(rhs).tolist(), np.int64).T
        residues[np.ix_([position[i] for i in block_free], block_basis)] = -solved % prime
    if free and frame["dimension"]:
        assert not any((nmod_mat(residues.tolist(), prime) * nmod_mat(table.tolist(), prime)).entries())
    return residues, free


def crt_extend(old, modulus, new, prime):
    correction = ((new - old % prime) % prime * pow(modulus % prime, -1, prime)) % prime
    if modulus * prime < 2**63:
        return old + modulus * correction, modulus * prime
    return old.astype(object) + modulus * correction.astype(object), modulus * prime


def reconstruct(residues, modulus):
    lookup = {int(value): native.rational_reconstruction(int(value), modulus)
              for value in np.unique(residues)}
    return [{int(index): lookup[int(row[index])] for index in np.flatnonzero(row)}
            for row in residues]


def certify_zero(rows, frame, workdir):
    integral, denominators = native.clear_rows(rows)
    degree = max((native.nferm(word) for row in integral for word in row), default=0)
    bound = native.polynomial_bound(integral, frame["rank"], frame["length"], degree)
    if not any(integral) or not frame["dimension"]:
        return {"passed": True, "rows": len(rows), "integer_absolute_bound": bound,
                "crt_modulus": 1, "checks": [], "denominators": denominators,
                "zero_dimension_character": not frame["dimension"]}
    modulus, checks = 1, []
    for prime in primes():
        values = evaluate(integral, frame, prime, workdir, controls=not checks)
        if np.any(values):
            return {"passed": False, "prime": prime,
                    "nonzero_coordinates": int(np.count_nonzero(values))}
        modulus *= prime
        checks.append({"prime": prime, "zero_coordinates": int(values.size)})
        if modulus > 2 * bound:
            return {"passed": True, "rows": len(rows), "integer_absolute_bound": bound,
                    "crt_modulus": modulus, "checks": checks, "denominators": denominators,
                    "maximum_fermion_degree_for_bound": degree,
                    "zero_dimension_character": False}
    raise AssertionError("unreachable")


def complete_relations(rows, table, frame, workdir, checkpoint=None):
    residues, free = relation_residues(table, frame, BASE_PRIME)
    if not free:
        return [], [], {"passed": True, "rows": 0, "relation_dimension": 0,
                        "independent_free_rows": [], "checks": [], "crt_modulus": 1,
                        "integer_absolute_bound": 0, "reconstruction_primes": [],
                        "failed_reconstructions": []}
    accumulated, modulus = residues, BASE_PRIME
    used, failures = [BASE_PRIME], []
    for prime in primes():
        if prime != BASE_PRIME:
            values = evaluate(rows, frame, prime, workdir)
            try:
                new, new_free = relation_residues(values, frame, prime)
            except ZeroDivisionError:
                failures.append({"prime": prime, "reason": "fixed pivot minor vanishes"})
                continue
            assert new_free == free
            accumulated, modulus = crt_extend(accumulated, modulus, new, prime)
            used.append(prime)
        try:
            coefficients = reconstruct(accumulated, modulus)
        except ValueError as error:
            failures.append({"modulus": modulus, "reason": str(error)})
            continue
        polynomials = [native.combine(rows, vector) for vector in coefficients]
        proof = certify_zero(polynomials, frame, workdir)
        if checkpoint:
            checkpoint("finite identity reconstruction attempt", length=frame["length"],
                       modulus=modulus, passed=proof["passed"])
        if not proof["passed"]:
            failures.append(proof)
            continue
        assert all(coefficients[i].get(free[j], 0) == int(i == j)
                   for i in range(len(free)) for j in range(len(free)))
        proof.update(relation_dimension=len(free), independent_free_rows=free,
                     reconstruction_primes=used, failed_reconstructions=failures)
        return coefficients, polynomials, proof
    raise AssertionError("unreachable")


class NativeSpace:
    """Complete native space and exact conversions, without saved sector input."""

    full_weight_space = False
    generate_rows = staticmethod(native.highest_weights)
    frame_builder = staticmethod(complete_frame)

    def __init__(self, rank, weight, length, workdir, checkpoint=None):
        assert isinstance(rank, int) and rank >= 2
        assert len(weight) == 5 and all(isinstance(x, int) and x >= 0 for x in weight)
        assert isinstance(length, int) and length >= 0
        if not self.full_weight_space:
            assert weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
        self.rank, self.weight, self.length = rank, tuple(weight), length
        self.workdir = Path(workdir)
        self.workdir.mkdir(parents=True, exist_ok=True)
        graded, self.generation = self.generate_rows(self.weight, length)
        self.rows = [row for degree in sorted(graded) for row in graded[degree]]
        self.formal_dimension = len(self.rows)
        self.formal_fermion_dimensions = {degree: len(rows) for degree, rows in graded.items()}
        if checkpoint:
            checkpoint("complete formal highest-weight space", length=length,
                       dimension=len(self.rows), fermion_degrees=self.formal_fermion_dimensions)
        table, self.frame = self.frame_builder(self.rows, rank, self.weight, length, workdir,
                                              2026120401 + 6151 * length)
        self.frame["backend"] = frame_backend_information()
        self.dimension = self.frame["dimension"]
        self.basis_indices = self.frame["minor_rows"]
        self.finite_rows = [self.rows[i] for i in self.basis_indices]
        if checkpoint:
            checkpoint("complete native frame", length=length, dimension=self.dimension,
                       determinant=self.frame["determinant"])
        self.relations, self.relation_polynomials, self.relation_proof = complete_relations(
            self.rows, table, self.frame, workdir, checkpoint)
        self.projection = [{} for _ in self.rows]
        finite_indices = {source: i for i, source in enumerate(self.basis_indices)}
        for source, i in finite_indices.items():
            self.projection[source] = {i: Fraction(1)}
        free = self.relation_proof["independent_free_rows"]
        for source, relation in zip(free, self.relations):
            self.projection[source] = {finite_indices[i]: -value for i, value in relation.items()
                                       if i != source}
        assert all(not apply(self.projection, relation) for relation in self.relations)
        self._coordinates = {}
        self._by_shape = defaultdict(list)
        for i, row in enumerate(self.rows):
            shapes = {native.shape(word) for word in row}
            assert len(shapes) == 1
            self._by_shape[next(iter(shapes))].append(i)
        if checkpoint:
            checkpoint("complete rational finite-colour quotient", length=length,
                       formal_dimension=len(self.rows), native_dimension=self.dimension,
                       all_relations=len(self.relations))

    def formal_coordinates(self, polynomial):
        pieces = defaultdict(dict)
        for word, value in polynomial.items():
            if value:
                pieces[native.shape(word)][word] = value
        result = {}
        for shape, piece in pieces.items():
            if shape not in self._by_shape:
                raise ValueError("Output lies outside the complete target weight/highest-weight space")
            if shape not in self._coordinates:
                span = ExactSpan()
                for index in self._by_shape[shape]:
                    assert span.append(self.rows[index], index)
                self._coordinates[shape] = span
            coordinates = self._coordinates[shape].express(piece)
            add_scaled(result, coordinates, 1)
        assert native.combine(self.rows, result) == {k: v for k, v in polynomial.items() if v}
        return result

    def project(self, polynomial):
        return apply(self.projection, self.formal_coordinates(polynomial))

    def export(self):
        return {"rank": self.rank, "weight": self.weight, "length": self.length,
                "full_weight_space": self.full_weight_space,
                "raising_equations_imposed": not self.full_weight_space,
                "formal_dimension": self.formal_dimension, "dimension": self.dimension,
                "formal_fermion_dimensions": self.formal_fermion_dimensions,
                "formal_rows": native.export_rows(self.rows), "generation": self.generation,
                "finite_basis_indices": self.basis_indices,
                "relations": export_vectors(self.relations),
                "projection": export_vectors(self.projection),
                "frame": self.frame, "relation_proof": self.relation_proof}
