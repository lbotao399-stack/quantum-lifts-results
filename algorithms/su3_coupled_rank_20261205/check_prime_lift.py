"""Check the three residue vectors and both lattice bounds independently in integer arithmetic."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import prod
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat
import numpy as np

from verify import DATA, HERE, pinned


def prefix_determinants(matrix):
    """Fraction-free symmetric elimination gives all leading Gram determinants."""
    a = [row.copy() for row in matrix]
    previous = 1
    determinants = [previous]
    for k in range(len(a)):
        pivot = a[k][k]
        if pivot <= 0:
            raise ArithmeticError("Dependent integer basis")
        for i in range(k+1,len(a)):
            for j in range(i,len(a)):
                v,r = divmod(pivot*a[i][j]-a[i][k]*a[k][j],previous)
                if r:
                    raise ArithmeticError("Inexact Gram elimination")
                a[i][j] = a[j][i] = v
        determinants.append(pivot)
        previous = pivot
    return determinants


def verify(repository, report, witnesses):
    primes = report["primes"]
    modulus = prod(primes)
    if primes != [1000003,1000033,1000037] or modulus != report["modulus"]:
        raise ValueError("Unexpected production modulus")
    payloads = [gzip.decompress(pinned(repository,DATA+"first_prime_solution.npy.gz"))]
    for filename,entry in (("solution_receipts_20261118","second_solve_compact/particular.npy"),
                           ("third_prime_solution","particular.npy")):
        with ZipFile(BytesIO(pinned(repository,DATA+filename+".zip"))) as archive:
            payloads.append(archive.read(entry))
    columns = [np.load(BytesIO(raw),allow_pickle=False).tolist() for raw in payloads]
    units = [(modulus//p)*pow(modulus//p,-1,p) for p in primes]
    residues = [sum(x*c for x,c in zip(triple,units,strict=True)) % modulus for triple in zip(*columns,strict=True)]
    if sha256(np.asarray(residues,dtype="<u8").tobytes()).hexdigest() != report["coefficient_residues_sha256"]:
        raise ArithmeticError("The three native vectors give different congruences")
    counts = []
    for j,(w,info) in enumerate(zip(witnesses,report["orders"],strict=True)):
        start,stop = ((0,28311),(28311,77639))[j]
        native = [residues[i] for i in w["indices"]]
        matrix = w["basis"]
        dim = len(matrix)
        if (len(set(w["indices"])) != dim-1 or any(not start<=i<stop for i in w["indices"])
                or any((a-row[0]*b) % modulus for row in matrix for a,b in zip(row[1:],native,strict=True))
                or abs(int(fmpz_mat(matrix).det())) != modulus**(dim-1)):
            raise ArithmeticError("Invalid congruence-lattice basis")
        gram = [[sum(u*v for u,v in zip(a,b,strict=True)) for b in matrix] for a in matrix]
        dets = prefix_determinants(gram)
        bound = info["common_height_at_least"]
        if (any(b <= dim*(bound-1)**2*a for a,b in zip(dets[:-1],dets[1:],strict=True))
                or not any(b <= dim*bound**2*a for a,b in zip(dets[:-1],dets[1:],strict=True))):
            raise ArithmeticError("The printed shortest-vector bound is incorrect")
        if sum(bool(x) for x in residues[start:stop]) != info["proved_nonzero"]:
            raise ArithmeticError("Incorrect rational nonzero count")
        counts.append(dim)
    return {"CRT_coefficients":len(residues),"prime_congruences":len(primes)*len(residues),
            "verified_leading_Gram_determinants":counts,"proved_nonzero_coordinates":sum(bool(x) for x in residues)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,default=HERE)
    p.add_argument("--report",type=Path,default=HERE/"data/prime-lift.json")
    p.add_argument("--certificate",type=Path,default=HERE/"data/prime-lattices.json.gz")
    p.add_argument("--write",type=Path)
    a = p.parse_args()
    info = json.loads(a.report.read_bytes())
    witness = json.loads(gzip.decompress(a.certificate.read_bytes()))
    result = verify(a.repository,info,witness)
    witness[0]["basis"][0][1] += 1
    try:
        verify(a.repository,info,witness)
    except ArithmeticError:
        result["changed_lattice_entry_rejected"] = True
    else:
        raise ArithmeticError("A changed lattice certificate was accepted")
    encoded = json.dumps(result,indent=2)+"\n"
    if a.write:
        a.write.write_text(encoded)
    print(encoded,end="")
