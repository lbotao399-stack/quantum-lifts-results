"""Replay the USp(4) quotient-torsion witness with the original two data packets.

Requires Python 3.10+ and a C++17 compiler. See README.md for the pinned paths.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
RUNTIME = Path("algorithms/su3_independent_prime_20261118/runtime/work")
SYMPLECTIC = Path("algorithms/so7_cartan_target_20261118/native")
ENGINE = Path("algorithms/dual_singlets_20261118/taylor_hooks/native")
NATIVE_HASHES = {
    SYMPLECTIC / "q1_sp.py": "05fe5d72df92c6441b881a0237486ade74b40f31052447e37480e143a33fee99",
    SYMPLECTIC / "q1d_sp_exact.py": "cdbab37a109f30f0507bf2f5a348ca92786ebb81661e707b69eb85936a7ed3c9",
    RUNTIME / "sp3-native.nosync/sp_environment.py": "89d4fca7f8f82a073b0cf7ea53d8f5c1aed308eaf3bad8a1fdd3570809165c09",
    RUNTIME / "cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py":
        "0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5",
    RUNTIME / "cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/words.py":
        "779c524c1283715feb6fe03d50fa8b23d596f04d134d791daa8394524d2a5dc8",
    ENGINE / "sha256.json": "e9b4b27cc87fc4970ea43b65db417227695c90c9569a8d065f7c660bfec8f525",
}


def read_record(folder, name, hashes):
    path = folder / name
    if path.is_file():
        data = path.read_bytes()
    else:
        parts = sorted((folder / "artifact_chunks").glob(name + ".part*"))
        if not parts:
            raise FileNotFoundError(path)
        data = b"".join(part.read_bytes() for part in parts)
    assert hashlib.sha256(data).hexdigest() == hashes[name], name
    return json.loads(gzip.decompress(data))


def decode(word):
    return tuple(tuple((plus, minus, tuple(theta)) for plus, minus, theta in tr) for tr in word)


def combination(coefficients, rows):
    result = Counter()
    for index, coefficient in coefficients.items():
        for word, n in rows[index].items():
            result[word] += coefficient * n
    return {word: n for word, n in result.items() if n}


def pairing(row, column):
    return sum(n * column.get(word, 0) for word, n in row.items())


def matrix_vector(matrix, vector):
    return [sum(Fraction(row[i]) * coefficient for i, coefficient in vector.items() if row[i] != "0")
            for row in matrix]


def sparse(vector):
    return {i: n for i, n in enumerate(vector) if n}


def read_frame(folder, length, hashes):
    frame = read_record(folder, f"frames_Y{length}_offset0.json.gz", hashes)
    t = 8 - length
    assert frame["weight"] == [t, t, 4-t, 3-t, 3-t] and frame["length"] == length
    rows = [row for degree in sorted(frame["basis"], key=int) for row in frame["basis"][degree]]
    return [{decode(word): n for n, word in row} for row in rows]


def check_grading(polynomial, t):
    for word in polynomial:
        letters = [letter for trace in word for letter in trace]
        assert len(letters) == 8 - t
        assert [sum(letter[j] for letter in letters) for j in (0, 1)] == [t, t]
        assert [sum(i in theta for _, _, theta in letters) for i in range(3)] == [4-t, 3-t, 3-t]
        # An order-r fan consumes 3r flavour slots on r+1 letters.
        sizes = sorted((len(theta) for _, _, theta in letters), reverse=True)
        assert all(sum(sizes[:r+1]) < 3*r for r in range(2, len(letters)))


def quantum_replay(native, folder, packet):
    for name, expected in NATIVE_HASHES.items():
        assert hashlib.sha256((native / name).read_bytes()).hexdigest() == expected, name
    sys.path[:0] = [str(native / SYMPLECTIC), str(native / RUNTIME / "sp3-native.nosync")]
    from sp_environment import canonical
    from fortuity.full.words import Q_multi
    from q1d_sp_exact import Q1d_multi

    @lru_cache(maxsize=24000)
    def tree_word(word):
        return canonical(Q_multi(word))

    def tree(poly):
        result = Counter()
        for word, coefficient in poly.items():
            for target, n in tree_word(word).items():
                result[target] += coefficient * n
        return {w: n for w, n in result.items() if n}

    def first(poly, dimension):
        result = Counter()
        for word, coefficient in poly.items():
            for target, n in canonical(Q1d_multi(word, dimension, "Sp")).items():
                result[target] += coefficient * n
        return {w: n for w, n in result.items() if n}

    hashes = packet["input_sha256"]
    frames = [read_frame(folder, y, hashes) for y in (8, 7, 6, 5)]
    metric8 = read_record(folder, "finite_metric_Y8.json.gz", hashes)
    source_rel = {j: Fraction(c) for j, c in packet["source_relation_columns"]}
    coordinates = sparse(matrix_vector(metric8["null_relations"], source_rel))
    assert not any(matrix_vector(metric8["embedding_of_all_formal_rows"], coordinates))
    source = combination(coordinates, frames[0])
    assert len(source) == packet["source_terms"] == 2139 and not tree(source)
    check_grading(source, 0)
    del metric8

    metric = read_record(folder, "finite_metric_Y7.json.gz", hashes)
    detector = {decode(word): n for word, n in packet["detector"]}
    assert len(detector) == 54
    on_basis = [pairing(detector, tree(row)) for row in frames[1]]
    on_relations = matrix_vector(list(zip(*metric["null_relations"])), sparse(on_basis))
    assert len(on_relations) == 211 and not any(on_relations)

    stored = packet["corrections_in_frame"]
    for t, rows in enumerate(stored, 1):
        assert len({i for i, _ in rows}) == len(rows)
        assert all(0 <= i < len(frames[t]) and 1 <= len(c) <= t+1 for i, c in rows)

    # Q1 is affine in the closed-colour dimension. Each order-t residual has
    # degree at most t in D. Four evaluations settle t=1,2,3 identically.
    for dimension in (2, 4, 6, 8):
        previous = source
        for t, rows in enumerate(stored, 1):
            coefficients = {i: sum(Fraction(c) * dimension**k for k, c in enumerate(poly))
                            for i, poly in rows}
            current = combination(coefficients, frames[t])
            check_grading(current, t)
            rhs = first(previous, dimension)
            assert tree(current) == {w: -c for w, c in rhs.items()}
            if dimension == 4:
                row = packet["four_colour_checks"][t-1]
                assert (len(current), len(rhs)) == (row["correction_terms"], row["first_terms"])
                if t == 1:
                    assert pairing(detector, rhs) == Fraction(packet["detector_on_first"]) == 160
                    finite_first = matrix_vector(metric["embedding_of_all_formal_rows"], coefficients)
            previous = current
        assert not first(previous, dimension)
        print(f"D={dimension}: all formal word identities hold.")

    harmonic = read_record(folder, "harmonic_Y7.json.gz", hashes)
    assert harmonic["harmonic_dimension"] == 1
    indices = harmonic["finite_basis_indices"]
    assert indices == metric["independent_basis_indices"] and len(indices) == 605
    coefficients = sparse([Fraction(row[0]) for row in harmonic["harmonic_coefficients"]])
    expected = {key: Fraction(value) for key, value in packet["radial"].items()}
    harmonic_boundary = sum(n * on_basis[indices[j]] for j, n in coefficients.items())
    assert harmonic_boundary == expected["detector_on_harmonic_boundary"]
    factor = -Fraction(160) / harmonic_boundary
    assert factor == expected["coefficient_in_archived_harmonic"]
    metric_harmonic = matrix_vector(metric["physical_gram"], coefficients)
    norm = sum(n * metric_harmonic[j] for j, n in coefficients.items())
    mixed = sum(x*y for x, y in zip(finite_first, metric_harmonic, strict=True))
    assert norm == Fraction(harmonic["harmonic_gram"][0][0]) == expected["tree_norm_harmonic"]
    assert mixed == factor * norm == expected["radial_pairing"]
    assert mixed*mixed/norm == expected["tree_norm_divided_state"]
    print(f"211 relation pairings vanish; the first variation pairs to 160.")
    print(f"Archived harmonic coefficient {factor}; tree norm squared {mixed*mixed/norm}.")


def check_incoming(native):
    root = native / ENGINE
    for name, digest in json.loads((root / "sha256.json").read_bytes()).items():
        assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest
    env = dict(os.environ, PAR_THREADS="1", A_CHECK="1", A_VERB="0")
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "chain")
        subprocess.run(["c++", "-O2", "-std=c++17", "-pthread", str(root / "engine.cpp"),
                        "-o", binary], check=True)
        for seed, prime in ((783872, 1000003), (783775, 2147483647)):
            cmd = [binary, "chain", "Sp2", "4", "3", "3", "0", "0", "7", "7", str(seed), str(prime)]
            record = json.loads(subprocess.check_output(cmd, env=env))
            block, = record["blocks"]
            assert record["prime"] == prime and record["sector"] == [4, 3, 3, 0, 0]
            assert [block[k] for k in ("Y", "dim", "rank_in", "rank_out", "h")] == [7, 162, 59, 103, 0]
    print("Both incoming-source rank checks give 162 - 59 - 103 = 0.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-repo", required=True, type=Path)
    parser.add_argument("--physical-block", required=True, type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    sys.dont_write_bytecode = True
    packet = json.loads((HERE / "certificate.json").read_bytes())
    quantum_replay(args.native_repo.resolve(), args.physical_block.resolve(), packet)
    check_incoming(args.native_repo.resolve())
