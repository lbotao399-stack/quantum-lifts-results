"""Rebuild the orthogonal restriction tests and all five SU(2) threshold singlet slices.

Supply a local checkout of the calculation commit and its NumPy/SciPy/python-flint
environment. The C++17 singlet engine is built once and runs one worker at a time.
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
PIN = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"


def threshold_slices(dual, executable):
    native = dual / "taylor_hooks/native"
    for name, digest in json.loads((native / "sha256.json").read_bytes()).items():
        assert hashlib.sha256((native / name).read_bytes()).hexdigest() == digest
    subprocess.run(["c++", "-O2", "-std=c++17", "-pthread", str(native / "engine.cpp"),
                    "-o", str(executable)], check=True)
    expected = [(11, 4, 6, 1, 0), (124, 42, 77, 5, 5), (223, 76, 147, 0, 0),
                (77, 11, 60, 6, 6), (3, 0, 3, 0, 0)]
    targets = [(116, 77, 39, 0, 0), (258, 147, 100, 11, 11),
               (109, 60, 49, 0, 0), (8, 3, 4, 1, 1)]
    fields = ("dim", "rank_in", "rank_out", "h", "rho")
    env = dict(os.environ, PAR_THREADS="1", A_CHECK="1", A_VERB="0")
    env.pop("A_NORHO", None)
    for seed, prime in ((783872, 1000003), (783775, 2147483647)):
        for t, row in enumerate(expected):
            degrees = [4 - t] * 3 + [t, t]
            length = 7 - t
            last = length + int(t > 0)
            command = [str(executable), "chain", "SU2",
                       *map(str, [*degrees, length, last, seed, prime])]
            result = json.loads(subprocess.check_output(command, env=env))
            assert result["sector"] == degrees and result["prime"] == prime
            block, *adjacent = result["blocks"]
            assert block["Y"] == length and block["F"] == 1
            assert tuple(block.get(key, 0) for key in fields) == row
            if t:
                target, = adjacent
                assert target["Y"] == 8-t and target["h"] == target["rho"]
                assert tuple(target.get(key, 0) for key in fields) == targets[t-1]
    print("Threshold tree upper bounds at both primes: 1, 5, 0, 6, 0.")
    print("The four possible outgoing targets have rational Cartan-kernel upper bound zero.")


def threshold_products():
    from flint import fmpz_mat
    from sp3_omega_product_replay import check_factor, diagonal, odd_jet, ordered
    from sp3_omega_products import raising, weight

    @lru_cache(None)
    def cartan(factors):
        if not factors:
            return {(): 1}
        result = Counter()
        for prefix, previous in cartan(factors[:-1]).items():
            for term, entry in diagonal(factors[-1]).items():
                sign, word = ordered(prefix + term, odd_jet)
                if sign:
                    # Each even defining trace has two opposite Cartan eigenvalues.
                    result[word] += 2 * previous * entry * sign
        return {word: entry for word, entry in result.items() if entry}

    records = json.loads(gzip.decompress((HERE / "threshold-products.json.gz").read_bytes()))
    expected = [(5, 32614907904, 810062), (6, 97844723712, 430180)]
    for record, (count, determinant, residue) in zip(records, expected, strict=True):
        t = record["t"]
        assert record["weight"] == [t, t, 4-t, 4-t, 4-t]
        columns = [tuple(map(tuple, slots[0])) for slots in record["columns"]]
        assert all(len(slots) == 1 for slots in record["columns"])
        rows = []
        checked_factors = set()
        for recipe in record["recipes"]:
            coordinates = Counter()
            variations = Counter()
            for raw, coefficient in recipe:
                factors = tuple(map(tuple, raw))
                assert len(factors) * 2 == record["length"] == 7-t
                assert tuple(map(sum, zip(*map(weight, factors)))) == tuple(record["weight"])
                for factor in factors:
                    if factor not in checked_factors:
                        assert sum(factor[:5]) == 2
                        check_factor(factor)
                        checked_factors.add(factor)
                for key, entry in raising(factors).items():
                    variations[key] += coefficient * entry
                for word, entry in cartan(factors).items():
                    coordinates[word] += coefficient * entry
            assert not any(variations.values())
            rows.append([coordinates.get(column, 0) for column in columns])
        assert len(rows) == len(columns) == count
        det = int(fmpz_mat(rows).det())
        assert det == determinant
        assert det % 1000003 == record["determinant_mod_prime"] == residue
        print(f"Threshold t={t}: {count} stable singlets, integer determinant {det}.")


def native_results(repo):
    dual = repo / "algorithms/dual_singlets_20261118"
    if subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip() != PIN:
        raise ValueError(f"Use the native calculation checkout at {PIN}")
    sys.dont_write_bytecode = True
    sys.path[:0] = [str(dual / "orthogonal_glueballs"), str(dual),
                    str(repo / "algorithms/su3_j34_20261118")]
    import first_family
    from orthogonal_glueball_first_pair import highest_product
    from su3_level36_scalar_channel import WORDS, load_words, published_core, witness
    import odd_restriction

    original = first_family.verify()
    assert original["local_orientations"] == {7: [1, 12], 11: [1, 12]}
    assert first_family.check_local(8) == [1, 12]
    for colours, expected in ((7, [15, -18]), (8, [18, -18])):
        terms = highest_product(colours, 4, 1)["terms"]
        sums = [sum(Fraction(row["contribution"]) for row in terms if row["outputs"] == size)
                for size in (1, 2)]
        assert sums == expected
    print("SO(8) to SO(7): (18 - 18) - (15 - 18) = 3.")
    odd_restriction.verify(dual)
    words = load_words(WORDS)
    certificate = witness(published_core(words), (5, 4, 4, 4), words)
    archived = json.loads((dual / "taylor_hooks/su3_bmn_sources/quartic.json").read_bytes())
    assert json.loads(json.dumps(certificate)) == archived["core"]
    assert certificate["pairing"] == "-20" and certificate["predecessor_trace_words"] == 197
    print("Threshold: exact pairing -20, all 197 predecessor traces annihilated.")
    with TemporaryDirectory() as folder:
        threshold_slices(dual, Path(folder) / "singlet-engine")
    threshold_products()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-repo", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable Python assertions")
    native_results(args.native_repo.resolve())
