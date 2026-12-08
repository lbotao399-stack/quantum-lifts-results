"""Certify congruences and height bounds for the original rational pivot solution."""
import argparse
from collections import Counter
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat
import numpy as np

from verify import DATA, HERE, pinned, rank_profile


PRIMES = (1000003, 1000033, 1000037)
MODULUS = prod(PRIMES)


def native_vectors(repository):
    ranks = rank_profile(repository)
    order = json.loads(pinned(repository, DATA + "source_order_20261119.json"))
    if order["primes"] != list(PRIMES) or order["variables"] != 77639 or len(order["profiles"]) != 74:
        raise ValueError("The three native source orders disagree")
    first = json.loads(pinned(repository, DATA + "first_prime_residuals_20261118.json"))
    payloads = [gzip.decompress(pinned(repository, DATA + "first_prime_solution.npy.gz"))]
    reports = [first]
    free_bytes = []
    for name, prefix in (("solution_receipts_20261118", "second_solve_compact/"), ("third_prime_solution", "")):
        with ZipFile(BytesIO(pinned(repository, DATA + name + ".zip"))) as arc:
            reports.append(json.loads(arc.read(prefix + "result.json")))
            payloads.append(arc.read(prefix + "particular.npy"))
            free_bytes.append(arc.read(prefix + "free_variables.npy"))
    if free_bytes[0] != free_bytes[1] or first["free_sha256"] != sha256(free_bytes[0]).hexdigest():
        raise ValueError("The charts prescribe different free coordinates")
    free = np.load(BytesIO(free_bytes[0]), allow_pickle=False)
    if (free.shape != (27492,) or free.dtype.kind not in "iu" or np.any(free[1:] <= free[:-1])
            or int(free[0]) < 0 or int(free[-1]) >= 77639):
        raise ValueError("Invalid ordered original free index set")
    targets = {(1,t) for t in range(13)} | {(2,t) for t in range(37)}
    vectors = []
    for p,raw,report in zip(PRIMES,payloads,reports,strict=True):
        rank = report.get("rank",report.get("equation_rank"))
        if (report["prime"] != p or report["variables"] != 77639 or rank != ranks["joint_rank_over_Q"]
                or sha256(raw).hexdigest() != report.get("solution_sha256",report.get("particular_sha256"))):
            raise ArithmeticError("The native particular or full pivot rank changed")
        residuals = report["residuals"]
        by_target = {(r.get("equation",r.get("order")),r["target"]):r for r in residuals}
        if (len(residuals) != 50 or set(by_target) != targets or any(r["nonzero"] for r in residuals)
                or [sum(r["coordinates"] for (k,_),r in by_target.items() if k == j)
                    for j in (1,2)] != [34901,65406]):
            raise ArithmeticError("The production residual receipt is incomplete")
        vector = np.load(BytesIO(raw),allow_pickle=False)
        if (vector.shape != (77639,) or vector.dtype.kind not in "iu" or np.any(vector < 0)
                or np.any(vector >= p) or np.any(vector[free])):
            raise ValueError("The prime vector is outside its original gauge")
        vectors.append(vector.astype(np.int64))
    # Successive Chinese remainder lifts, with every product below 2**63.
    p,q,r = PRIMES
    a,b,c = vectors
    residues = a + p * (((b-a) % q) * pow(p,-1,q) % q)
    residues += (p*q) * (((c-residues) % r) * pow(p*q,-1,r) % r)
    if any(not np.array_equal(residues % prime,vector) for prime,vector in zip(PRIMES,vectors,strict=True)):
        raise ArithmeticError("The combined residue differs from a native coefficient")
    return residues, free


def short_fraction(x, bound):
    """All reduced fractions in this box occur at Euclidean remainders."""
    left, right = MODULUS, x
    p0, p1 = 0, 1
    while right > bound:
        q, remainder = divmod(left,right)
        left, right = right, remainder
        p0, p1 = p1, p0-q*p1
    if abs(p1) > bound or gcd(right,p1) != 1 or gcd(p1,MODULUS) != 1:
        return None
    if (p1*x-right) % MODULUS:
        raise ArithmeticError("Invalid Euclidean remainder")
    return Fraction(right,p1)


def first_distinct(residues, start, stop, count):
    selected = []
    seen = {0}
    for i in range(start,stop):
        value = int(residues[i])
        if value not in seen:
            selected.append(i)
            seen.add(value)
            if len(selected) == count:
                return selected
    raise ValueError("Insufficient distinct native residues")


def lattice_basis(residues, indices):
    count = len(indices)
    matrix = fmpz_mat(count+1,count+1)
    matrix[0,0] = 1
    for j,i in enumerate(indices,1):
        matrix[0,j] = int(residues[i])
        matrix[j,j] = MODULUS
    return [[int(x) for x in row] for row in matrix.lll().tolist()]


def height_lower_bound(rows, residues):
    """Verify the integer lattice and bound its shortest nonzero vector."""
    size = len(rows)
    if (len(residues)+1 != size or any(len(row) != size for row in rows)
            or any((n-row[0]*x) % MODULUS for row in rows for n,x in zip(row[1:],residues,strict=True))):
        raise ValueError("The witness is outside the congruence lattice")
    basis = fmpz_mat(rows)
    if abs(int(basis.det())) != MODULUS**(size-1):
        raise ValueError("The witness spans a proper sublattice")
    gram = (basis*basis.transpose()).tolist()
    previous = 1
    norms = []
    for k in range(1,size+1):
        determinant = int(fmpz_mat([row[:k] for row in gram[:k]]).det())
        if determinant <= 0:
            raise ArithmeticError("The reduced lattice basis is singular")
        norms.append(Fraction(determinant,previous))
        previous = determinant
    v = min(norms)/size
    floor = isqrt(v.numerator//v.denominator)
    return floor + (floor*floor*v.denominator < v.numerator)


def source_denominators(repository):
    result = []
    prefix = "algorithms/su3_independent_prime_20261118/quantum_source/"
    manifest = json.loads(pinned(repository, prefix+"result.json"))["files"]
    for k in (1,2):
        name = f"Q{k}.json.gz"
        raw = pinned(repository, prefix+name)
        if sha256(raw).hexdigest() != manifest[name]:
            raise ValueError("The native quantum source changed")
        terms = json.loads(gzip.decompress(raw))["terms"]
        denominator = lcm(*(Fraction(c).denominator for c,_ in terms))
        if gcd(denominator,MODULUS) != 1:
            raise ArithmeticError("A production prime divides the direct source denominator")
        result.append({"order":k,"terms":len(terms),"coefficient_denominator":denominator})
    return result


def run(repository, certificate, create):
    residues, free = native_vectors(repository)
    bound = isqrt((MODULUS-1)//2)
    archived = json.loads(pinned(repository, DATA+"three_prime_reconstruction_20261119.json"))
    boxes = []
    witness = [] if create else json.loads(gzip.decompress(certificate.read_bytes()))
    if not create and len(witness) != 2:
        raise ValueError("Expected one lattice for each correction order")
    for j,(start,stop) in enumerate(((0,28311),(28311,77639))):
        values = list(map(int,residues[start:stop]))
        short = Counter(short_fraction(v,bound) is None for v in values)
        counts = archived["first_correction" if j == 0 else "second_correction"]
        if (short[True],short[False]) != (counts["unreconstructed"],counts["reconstructed"]):
            raise ArithmeticError("The independently calculated bounded fractions disagree")
        indices = first_distinct(residues,start,stop,40)
        if create:
            witness.append({"indices":indices,"basis":lattice_basis(residues,indices)})
        elif witness[j]["indices"] != indices:
            raise ValueError("The native coefficient indices changed")
        lower = height_lower_bound(witness[j]["basis"],[int(residues[i]) for i in indices])
        boxes.append({"order":j+1,"coordinates":stop-start,"free_fixed_to_zero":int(np.sum((start<=free)&(free<stop))),
                      "proved_nonzero":sum(v!=0 for v in values),"distinct_nonzero_residues":len(set(values)-{0}),
                      "individual_heights_exceeding_bound_at_least":short[True],"common_height_at_least":lower})
    if create:
        certificate.write_bytes(gzip.compress((json.dumps(witness,separators=(",",":"))+"\n").encode(),mtime=0))
    return {"primes":PRIMES,"modulus":MODULUS,"historical_free_coordinates":len(free),"historical_pivots":77639-len(free),
            "coefficient_residues_sha256":sha256(residues.astype("<u8").tobytes()).hexdigest(),
            "individual_reconstruction_bound":bound,"lattice_witness_coordinates_per_order":40,
            "orders":boxes,"direct_sources":source_denominators(repository)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=HERE)
    parser.add_argument("--certificate",type=Path,default=HERE/"data/prime-lattices.json.gz")
    parser.add_argument("--create",action="store_true")
    parser.add_argument("--write",type=Path)
    args = parser.parse_args()
    encoded = json.dumps(run(args.repository,args.certificate,args.create),indent=2)+"\n"
    if args.write:
        args.write.write_text(encoded)
    elif not args.create and encoded != (HERE/"data/prime-lift.json").read_text():
        raise ArithmeticError("The published prime-lift certificate changed")
    print(encoded,end="")
