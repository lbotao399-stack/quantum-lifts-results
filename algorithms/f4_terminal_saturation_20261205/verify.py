"""Verify the full original-coordinate minor and the native Ward equations."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile

import numpy as np

from certificate import baseline, HERE, PRIME

ALGORITHMS = HERE.parent


def eliminate(matrix):
    """Return original pivot columns and the signed determinant for a square matrix."""
    a = np.array(matrix, dtype=np.int64) % PRIME
    height, width = a.shape
    pivots, determinant = [], 1
    for col in range(width):
        i = len(pivots)
        if i == height:
            break
        candidates = np.flatnonzero(a[i:, col])
        if not len(candidates):
            continue
        chosen = i + int(candidates[0])
        if chosen != i:
            a[[i, chosen]] = a[[chosen, i]]
            determinant = -determinant
        pivot = int(a[i, col])
        determinant = determinant * pivot % PRIME
        factors = a[i+1:, col] * pow(pivot, -1, PRIME) % PRIME
        a[i+1:, col:] = (a[i+1:, col:] - factors[:, None] * a[i, col:]) % PRIME
        pivots.append(col)
    return pivots, determinant if len(pivots) == height == width else 0


def inverse(matrix):
    n = len(matrix)
    eye = np.eye(n, dtype=np.int64)
    a = np.concatenate([matrix, eye], axis=1) % PRIME
    for j in range(n):
        pivot = j + int(np.flatnonzero(a[j:, j])[0])
        a[[j, pivot]] = a[[pivot, j]]
        a[j] = a[j] * pow(int(a[j, j]), -1, PRIME) % PRIME
        factors = a[:, j].copy()
        factors[j] = 0
        a = (a - factors[:, None] * a[j]) % PRIME
    result = a[:, n:]
    if not np.array_equal(matrix @ result % PRIME, eye):
        raise ValueError("Failed to invert the native colour frame")
    return result


def unpack(work):
    public = ALGORITHMS / "f4_native_checkpoint_20261204/basis_saturation/publication"
    for name, parts in (("primary", public / "primary"),
                        ("first48", ALGORITHMS / "f4_terminal_20261205/publication/data")):
        subprocess.run([sys.executable, str(public / "unpack.py"), str(parts),
                        "--destination", str(work / name)], check=True, stdout=subprocess.DEVNULL)


def read_rows(folder):
    manifest = json.loads((folder / "rows.json").read_text())
    data = {}
    for block in manifest["blocks"]:
        raw = gzip.decompress((folder / block["file"]).read_bytes())
        if hashlib.sha256(raw).hexdigest() != block["raw_sha256"]:
            raise ValueError("Changed native row block")
        values = np.frombuffer(raw, dtype="<u2").reshape(len(block["ids"]), 5, 833)
        if values.max() >= PRIME:
            raise ValueError("Invalid residue")
        for n, row in zip(block["ids"], values):
            key = block["kind"], n
            if key in data:
                raise ValueError("Duplicate row ID")
            data[key] = row
    return data, manifest["replayed"]


def ward_checks(rows, seeds):
    path = ALGORITHMS / "f4_resume_20261204/native26.json.gz"
    generators = np.zeros((52, 26, 26), dtype=np.int64)
    for m, entries in enumerate(json.loads(gzip.decompress(path.read_bytes()))["matrices"]):
        for i, j, value in entries:
            generators[m, i, j] = int(value)
    flat = generators.reshape(52, 676)
    pivots, _ = eliminate(flat)
    if len(pivots) != 52:
        raise ValueError("Colour rank mismatch")
    inv = inverse(flat[:, pivots])

    def coordinates(x):
        literal = x.reshape(-1, 676) % PRIME
        coeff = literal[:, pivots] @ inv % PRIME
        if not np.array_equal(coeff @ flat % PRIME, literal):
            raise ValueError("Native commutator is outside the colour frame")
        return coeff

    for index, seed in enumerate(seeds):
        rng = random.Random(seed)
        coeff = np.array([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)])
        x = (coeff @ flat).reshape(4, 26, 26)
        brackets = np.stack([x[i] @ x[j] - x[j] @ x[i] for i in range(4) for j in range(i+1, 4)])
        bracket_colours = coordinates(brackets).reshape(312)
        tangents = np.stack([coordinates(generators @ field - field @ generators) for field in x])
        point = rows[:, index].astype(np.int64)
        scalar = point[:, 0]
        for start in (209, 521):
            if not np.array_equal(point[:, start:start+312] @ bracket_colours % PRIME, scalar):
                raise ValueError("A primitive has the wrong classical image")
        grad = point[:, 1:209].reshape(-1, 4, 52)
        if np.any(np.einsum("njc,jkc->nk", grad, tangents) % PRIME):
            raise ValueError("Gauge Ward equation failed")
        flavour = grad @ coeff.T % PRIME
        if np.any((np.diagonal(flavour, axis1=1, axis2=2) - scalar[:, None] * [4, 4, 4, 2]) % PRIME):
            raise ValueError("Flavour Euler equation failed")
        if any(np.any(flavour[:, j, i]) for j in range(4) for i in range(4)
               if i != j and (j == 3 or i < 3)):
            raise ValueError("Flavour shear equation failed")


def verify(work, folder):
    cert = json.loads((folder / "minor.json").read_text())
    register = json.loads((HERE / "registration.json").read_text())
    initial, _, _ = baseline(work / "primary", work / "first48")
    data, replayed = read_rows(folder)
    selected = [tuple(key) for key in cert["added"]]
    if len(set(selected)) != len(selected) or len(selected) != len(replayed):
        raise ValueError("Invalid native replay inventory")
    for kind, n in selected:
        row = data[kind, n]
        tokens = np.split(row, [1, 209, 521], axis=1)
        names = ("scalar", "gradient", "middle_preimage", "right_preimage")
        actual = {key: hashlib.sha256(v.tobytes()).hexdigest() for key, v in zip(names, tokens)}
        if actual != replayed[f"{kind}-{n:04d}"]:
            raise ValueError("A coefficient differs from the independent replay")
    rows = np.vstack([initial, *(data[k][:, 1:209].reshape(1040) for k in selected)])
    columns = cert["columns"]
    if len(set(columns)) != 704 or len(rows) != len(columns) or cert["rank"] != len(rows):
        raise ValueError("The certificate does not cover the complete terminal dimension")
    square = np.ascontiguousarray(rows[:, columns], dtype="<u2")
    if hashlib.sha256(square.tobytes()).hexdigest() != cert["minor_sha256"]:
        raise ValueError("Minor hash mismatch")
    _, determinant = eliminate(square)
    if not determinant or determinant != cert["determinant"]:
        raise ValueError("Determinant mismatch")
    damaged = square.copy()
    damaged[-1] = damaged[0]
    if eliminate(damaged)[1]:
        raise ValueError("Singular control accepted")
    ward_checks(np.stack(list(data.values())), register["point_seeds"])
    tampered = np.array([data[selected[0]]])
    tampered[0, 0, 0] = (int(tampered[0, 0, 0]) + 1) % PRIME
    try:
        ward_checks(tampered, register["point_seeds"])
    except ValueError as err:
        if "primitive" not in str(err):
            raise
    else:
        raise ValueError("Wrong classical image accepted")
    return {"rank": len(rows), "prime": PRIME, "determinant": determinant,
            "added_rows_replayed": len(selected), "included_rows_ward_checked": len(data),
            "new_gradient_entries_replayed": len(selected)*1040,
            "primitive_entries_replayed_each_side": len(selected)*1560,
            "singular_minor_rejected": True, "wrong_classical_image_rejected": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path, help="Reuse authenticated primary/ and first48/ directories")
    parser.add_argument("--data", type=Path, default=HERE / "data")
    args = parser.parse_args()
    if args.archive_root:
        result = verify(args.archive_root, args.data)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            unpack(work)
            result = verify(work, args.data)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
