"""Solve the first-order reverse Taylor identity through nine slots on two inputs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys


WARD = "algorithms/su3_j30_classical_ranks/bmn_return"
RUNTIME = "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
INPUTS = {
    WARD + "/reverse_ward.py": "8dbe07ccc7c5a3da26b50e46e7cdb35af607bfde766232cd9f4ab9ac4246a390",
    RUNTIME + "/so8-bmn/vendor/fortuity/full/letters.py": "0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5",
    RUNTIME + "/so8-bmn/vendor/fortuity/full/q1.py": "cdcb3b6cef93c8253f65ffe17b3f129a3abba320eae8d881055635c3cae05acb",
    RUNTIME + "/so8-protected/q1d_exact.py": "ff16e187f31f63888550ad2e2caabc81bf2b6c96a6046b093430da84c643e739",
}
DEGREE = 9


def operators(repository):
    for name, pin in INPUTS.items():
        if sha256((repository / name).read_bytes()).hexdigest() != pin:
            raise ValueError("Different native Ward input " + name)
    sys.path.insert(0, str(repository / WARD))
    import reverse_ward
    return reverse_ward


def inputs(ops, singles, pairs):
    # The coordinate canonicalization is local to a pair. Bound its working set.
    for i, word in enumerate(ops.examples(DEGREE, singles, pairs)):
        if i % 128 == 0:
            ops.canonical.cache_clear()
        yield word


def construct(ops):
    shear = ops.Ward(ops.cross_product(), 0, 1)
    count, rank, values = ops.system(shear, inputs(ops, (0,), ((0, 0), (0, 1))))
    return dict(spin=0, flavour=1, degree=DEGREE, equations=count, rank=rank,
                input_sha256=INPUTS, coefficients=ops.encode(values))


def verify(ops, record, colours):
    if ((record["spin"], record["flavour"], record["degree"]) != (0, 1, DEGREE)
            or record["input_sha256"] != INPUTS or not record["coefficients"]):
        raise ValueError("The coefficient packet has a different domain")
    values = ops.decode(record["coefficients"])
    if json.dumps(ops.encode(values)) != json.dumps(record["coefficients"]):
        raise ValueError("Invalid or duplicate rational coefficients")
    if colours:
        colour = ops.traceless_matrices()
        available = range(colour.n)
        if any(i not in available for i in colours) or len(set(colours)) != len(colours):
            raise ValueError("Expected distinct native colour basis labels")
        singles = colours
        pairs = [(i, j) for i in singles for j in available]
    else:
        colour = ops.cross_product()
        singles, pairs = (0,), ((0, 0), (0, 1))
    count, _, _ = ops.system(ops.Ward(colour, 0, 1), inputs(ops, singles, pairs), values)
    if not colours and count != record["equations"]:
        raise ArithmeticError("The exact Ward equation count changed")
    return dict(degree=DEGREE, input_colours=colours, equations=count,
                coefficient_sha256=sha256(json.dumps(record["coefficients"], separators=(",", ":")).encode()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    p.add_argument("--input-colours", type=int, nargs="+", help="Replay these input colours against all eight SU3 partner colours")
    p.add_argument("--receipt", type=Path, help="Write the native replay count")
    a = p.parse_args()
    if not __debug__ or ((a.input_colours or a.receipt) and not a.verify):
        p.error("Use assertions and a verification packet for native colour replay")
    ops = operators(a.repository.resolve())
    if a.out:
        record = construct(ops)
        encoded = (json.dumps(record, separators=(",", ":")) + "\n").encode()
        a.out.write_bytes(encoded)
        print(record["equations"], record["rank"], len(record["coefficients"]))
    else:
        receipt = verify(ops, json.loads(a.verify.read_bytes()), a.input_colours or [])
        if a.receipt:
            a.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
        print(json.dumps(receipt))
