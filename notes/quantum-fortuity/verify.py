"""Replay the native rank map and check the inputs to the level-24 quotient.

Requires Python 3.10+ and the two published Git objects pinned below.
"""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory


PRODUCT = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
CUSPS = "39a31d7542ae66760a46e1b9bfee4d7c44a287f8"
DUAL = "algorithms/dual_singlets_20261118"
BLOCK = f"{DUAL}/taylor_hooks/bmn_633"
AUDIT = f"{DUAL}/l24-so7-sp3/reps"
RUNTIME = "algorithms/su3_independent_prime_20261118/runtime/work"
ENGINE = f"{RUNTIME}/cluster-next-v2.nosync/work"
SYMPLECTIC = "algorithms/so7_cartan_target_20261118/native"


def blob(repo, commit, path):
    return subprocess.check_output(["git", "-C", str(repo), "show", f"{commit}:{path}"])


def copy_blob(repo, commit, source, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(blob(repo, commit, source))


def native_rank_maps(repo, tmp):
    for name in ("letters", "q1", "words"):
        path = f"fortuity/full/{name}.py"
        copy_blob(repo, PRODUCT, f"{ENGINE}/so8-bmn/vendor/{path}", tmp / path)
    for source in (
        f"{ENGINE}/so8-protected/q1d_exact.py",
        f"{RUNTIME}/sp3-native.nosync/sp_environment.py",
        f"{SYMPLECTIC}/q1_sp.py",
        f"{SYMPLECTIC}/q1d_sp_exact.py",
    ):
        copy_blob(repo, PRODUCT, source, tmp / Path(source).name)
    sys.path.insert(0, str(tmp))
    from fortuity.full.words import Q_multi
    from q1d_exact import Q1d_multi as orthogonal
    from q1d_sp_exact import Q1d_multi as symplectic
    from sp_environment import canonical

    x = (((0, 0, (0,)), (0, 0, (1, 2))),)
    triple = (((0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,))),)
    gauginos = (((0, 1, ()), (1, 0, ())),)
    assert canonical(Q_multi(x)) == {triple: 2}
    assert not canonical(Q_multi(triple)) and not canonical(Q_multi(gauginos))
    for group, sizes, action, expected, affine in (
        ("SO_odd", (5, 7, 9), orthogonal, (-12, -20, -28), (8, -4)),
        ("Sp", (4, 6, 8), symplectic, (-12, -16, -20), (-4, -2)),
    ):
        # The split of a two-letter word has at most one empty arc. Treating
        # the colour dimension as a polynomial variable fixes both coefficients.
        for dimension in (0, 1):
            assert canonical(action(x, dimension, group)) == {
                gauginos: affine[0] + affine[1] * dimension
            }
        coefficients = []
        for size in sizes:
            image = canonical(action(x, size, group))
            assert image == {gauginos: affine[0] + affine[1] * size}
            coefficients.append(image[gauginos])
            assert not canonical(action(gauginos, size, group))
            assert not canonical(action(triple, size, group))
        assert tuple(coefficients) == expected
        lower, middle, upper = coefficients
        correction = middle - upper
        assert (1, correction + upper) == (1, middle)
        assert (lower - middle) + (middle - upper) == lower - upper
        print(f"{group} {sizes}: {tuple(map(int, coefficients))}; "
              f"upper-to-middle off-diagonal {correction} * hbar")

    # The p=4 Pfaffian spectator extraction multiplies the native bilinear
    # action by -3/4. The five-letter contribution is -18 at each dimension.
    # replay.py independently rebuilds every active Pfaffian orientation.
    fourth_power = []
    for dimension in (8, 7):
        action = canonical(orthogonal(x, dimension, "SO_odd"))
        fourth_power.append(-Fraction(3, 4) * action[gauginos] - 18)
    assert fourth_power == [0, -3] and fourth_power[0] - fourth_power[1] == 3
    print("SO(8) to SO(7) first-page defect: +3 times [S^4].")


def product_receipts(repo):
    def record(filename):
        return json.loads(blob(repo, PRODUCT, f"{BLOCK}/{filename}"))

    ranks = record("resolved.json")["classical"]
    tree_products = []
    for gauge in ("SO7", "Sp3"):
        dims, differential = ranks[gauge]["dimensions"], ranks[gauge]["exact_ranks"]
        tree_products.append(dims["10"] - differential["9"] - differential["10"])
        assert dims["9"] == differential["8"] + differential["9"]
    assert tree_products == [21, 20]
    formal = json.loads(gzip.decompress(blob(repo, PRODUCT, f"{BLOCK}/formal.json.gz")))
    relation = record("relation.json")
    assert relation["formal_blocks"] == len(formal["blocks"]) == 52
    assert relation["formal_source"] - relation["formal_incoming_rank"] - relation["formal_outgoing_rank"] == 0
    lowered = json.loads(gzip.decompress(blob(repo, PRODUCT, f"{DUAL}/sp3_omega/lowered.json.gz")))
    assert lowered["cochains"] - lowered["incoming"]["rank"] - lowered["outgoing"]["rank"] == 1
    boundary = blob(repo, PRODUCT, f"{BLOCK}/relative.json.gz")
    exact = record("relative_verified.json")
    assert hashlib.sha256(boundary).hexdigest() == exact["coefficients_sha256"]
    assert exact["exact_zero_coordinates"] == 2689 and exact["upper_primitive_terms"] == 8428
    coefficient = Fraction(json.loads(gzip.decompress(boundary))["relative_coefficient"])
    assert coefficient == Fraction(exact["relative_coefficient"]) == -112
    normalized = json.loads(gzip.decompress(blob(repo, PRODUCT, f"{DUAL}/sp3_omega/cycle_replay.json.gz")))
    assert normalized["prime"] == relation["prime"]
    assert (relation["product_pairing"] - relation["primitive_first_pairing"]
            - coefficient * normalized["projected_lower_pairing_mod_prime"]) % relation["prime"] == 0
    assert record("primitive_verified.json")["exact_zero_coordinates"] == 1832
    returned = record("returned_a6_v2.json")
    assert [returned[name]["rank"] for name in ("incoming", "returned", "sum112")] == [1607, 1608, 1607]
    audit = blob(repo, CUSPS, f"{DUAL}/l24-so7-sp3/README.md").decode()
    slices = [tuple(map(int, row)) for row in re.findall(
        r"^\| \$\([^|]+\)_\{?\d+\}?\$ \| (\d+) → (\d+) \| (\d+) → (\d+) \|$", audit, re.M)]
    assert slices == [(21, 21, 20, 20), (0, 0, 1, 1), (130, 129, 129, 129), (0, 0, 0, 0)]
    assert sum(row[1] for row in slices) == sum(row[3] for row in slices) == 150
    so, sp = tree_products[0] + slices[2][1], tree_products[1] + slices[2][3]
    assert (so, sp, sp + 1) == (150, 149, 150)
    print("Archived rational relation: -112. Product directions: SO 150, USp 149.")


def cusp_representatives(repo, tmp):
    for name in ("trace_q0.py", "verify.py", "sp3-p0.json.gz",
                 "sp3-p0-defect.json.gz", "so7-cartan-null.json.gz"):
        copy_blob(repo, CUSPS, f"{AUDIT}/{name}", tmp / name)
    subprocess.run([sys.executable, str(tmp / "verify.py")], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Python assertions must be enabled")
    with TemporaryDirectory() as folder:
        native_rank_maps(args.repo, Path(folder) / "native")
        product_receipts(args.repo)
        cusp_representatives(args.repo, Path(folder) / "cusps")
