"""Check modular determinants and both orientations of the boundary solve."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np

from prime251_elimination import factor


def check_small():
    rng = np.random.default_rng(62141)
    cases = 0
    for size in (0, 1, 5, 18, 129):
        identity = np.eye(size, dtype=np.uint8)
        random = rng.integers(251, size=(size, size), dtype=np.uint8)
        matrices = [random, identity[::-1], np.zeros_like(identity)]
        if size > 1:
            singular = random.copy()
            singular[-1] = singular[0]
            matrices.append(singular)
        for matrix in matrices:
            exact = nmod_mat(size, size, matrix.ravel().tolist(), 251)
            expected = int(exact.det())
            rhs = rng.integers(251, size=(size, 7), dtype=np.uint8)
            for panel in (1, 4, 31, 128, 256):
                det, solution = factor(matrix, rhs, panel, 11)
                if det != expected or factor(matrix, block_size=panel)[0] != expected:
                    raise ArithmeticError("The determinant differs from FLINT")
                if expected:
                    reference = exact.solve(nmod_mat(size, 7, rhs.ravel().tolist(), 251))
                    if solution.shape != rhs.shape or solution.tolist() != reference.tolist():
                        raise ArithmeticError("The right solution differs from FLINT")
                elif solution is not None:
                    raise ArithmeticError("A singular matrix returned a solution")
                cases += 1
    return cases


def check_frame(folder):
    record = json.loads((folder/"4.json").read_bytes())
    values = np.load(folder/"products-at-3.npy", mmap_mode="r")
    if (record["group"], record["weight"], record["spin"], record["prime"]) != ("G2", [9, 3, 3], 4, 251):
        raise ValueError("Expected the exceptional spin-four ordinary-weight boundary")
    if values.dtype != np.dtype("<u2") or sha256(values).hexdigest() != record["evaluation_sha256"]:
        raise ValueError("The reconstructed boundary rectangle has the wrong digest")
    base = record["evaluation_columns"]
    used = set(base)
    extra = [i for i in range(values.shape[1]) if i not in used][:19]
    matrix = values[:, base]
    rhs = values[:, extra]
    det, right = factor(matrix, rhs)
    det_t, left = factor(matrix.T, rhs)
    if det != det_t or det != record["determinant"] or not det:
        raise ArithmeticError("The two determinants differ from the native image minor")
    for a, x in ((matrix, right), (matrix.T, left)):
        for start in range(0, len(a), 128):
            block = a[start:start+128].astype(np.int64)
            if not np.array_equal(block @ x.astype(np.int64) % 251, rhs[start:start+128]):
                raise ArithmeticError("Integer substitution fails on a boundary coordinate")
    return dict(rank=len(base), right_sides=len(extra), determinant=det,
                right_sha256=sha256(right).hexdigest(), transposed_sha256=sha256(left).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame", type=Path)
    args = parser.parse_args()
    print("FLINT controls", check_small(), flush=True)
    if args.frame:
        print(json.dumps(check_frame(args.frame)), flush=True)
