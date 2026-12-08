"""Certify the rational intersection of the determinant-flavour and third-jet images."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import fmpq_mat
import numpy as np

from determinant_image import HERE, P, SEEDS, calculate, generators, matrix, ranks
from verify import ADJOINT
from characters import centralizer, character, partitions, singlet_trace
from weight_check import fixed_weight


def adjoint_multiplicity():
    shape = (3,3,3,1)
    schur = sum(Fraction(character(shape,c)*singlet_trace(tuple(sorted(c+(1,)))),centralizer(c))
                for c in partitions(10))
    # This distinguished adjoint is an independent colour argument and carries no flavour slots.
    weyl = 0
    for perm in permutations(range(4)):
        sign = (-1)**sum(i>j for k,i in enumerate(perm) for j in perm[k+1:])
        weight = tuple(sorted(shape[i]+p-i for i,p in enumerate(perm)))
        weyl += sign*fixed_weight(weight,True)
    if schur!=118 or weyl!=118:
        raise ArithmeticError("The independent ten-first-jet adjoint multiplicities disagree")
    return int(schur)


def bracket_identity():
    f = np.zeros((52,52,52),dtype=np.int64)
    raw = ADJOINT.read_bytes()
    if sha256(raw).hexdigest()!="73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("Native adjoint data changed")
    for i, terms in enumerate(json.loads(gzip.decompress(raw))["scientific"]["matrices"]):
        for out,j,num,den in terms:
            if den!=1:
                raise ArithmeticError("Unexpected bracket denominator")
            f[i,out,j] = num
    g = generators()
    pairs = list(combinations(range(52),2))
    coefficients = np.stack([f[i,:,j] for i,j in pairs])
    if any(np.any(f[i,:,j]+f[j,:,i]) for i,j in pairs) or any(np.any(f[i,:,i]) for i in range(52)):
        raise ArithmeticError("Colour bracket is not alternating")
    if not np.array_equal(coefficients @ g.reshape(52,-1),
                          np.stack([(g[i]@g[j]-g[j]@g[i]).ravel() for i,j in pairs])):
        raise ArithmeticError("Original colour bracket and the adjoint coefficients disagree")
    for i in range(51):
        b = f[i,:,i+1:].T @ f.reshape(52,-1)
        expected = f[i] @ f[i+1:] - f[i+1:] @ f[i]
        if not np.array_equal(b.reshape(-1,52,52),expected):
            raise ArithmeticError("Native Jacobi expansion failed on an original basis pair")
    echelon,rank = matrix(coefficients.T%P).rref()
    rows = [next(j for j in range(echelon.ncols()) if echelon[i,j]) for i in range(rank)]
    det = int(matrix(coefficients[rows]%P).det())
    if rank!=52 or not det:
        raise ArithmeticError("The native bracket does not span the adjoint")
    return {"ordered_basis_pairs":[pairs[i] for i in rows],"bracket_minor":det,
            "defining_coordinates":len(pairs)*26**2,"nested_bracket_coordinates":len(pairs)*52**2}


def rational_annihilators():
    reports = []
    for seed in SEEDS:
        data = calculate(seed)
        jacobi = np.array(data["native_matrix"],dtype=np.int64)
        mod,dim = matrix(jacobi%P).nullspace()
        if dim!=104:
            raise ArithmeticError("Wrong Jacobi annihilator dimension")
        ker = np.asarray(mod.tolist(),dtype=np.int64)[:,:dim]
        pivots = data["target_columns"]
        free = [j for j in range(312) if j not in pivots]
        fixed = ker[free]
        lhs = fmpq_mat(jacobi[:,pivots].tolist())
        rhs = fmpq_mat((-jacobi[:,free]@fixed).tolist())
        lifted = lhs.solve(rhs,algorithm="dixon")
        if lhs*lifted!=rhs:
            raise ArithmeticError("A rational annihilator equation failed")
        digest = sha256()
        for i,row in enumerate(lifted.tolist()):
            for j,v in enumerate(row):
                n,d = int(v.numerator),int(v.denominator)
                if d%P==0 or n*pow(d,-1,P)%P != int(ker[pivots[i],j]):
                    raise ArithmeticError("Rational annihilator has the wrong reduction")
                digest.update((str(v)+"\n").encode())
        reports.append({"seed":seed,"pivots":pivots,"pivot_minor":data["determinant"],
                        "free_coordinates_sha256":sha256(fixed.astype("<u2").tobytes()).hexdigest(),
                        "rational_pivot_coordinates_sha256":digest.hexdigest()})
    return reports


def check(data, archive, review):
    primary = gzip.decompress(archive.read_bytes())
    if review and gzip.decompress(review.read_bytes()) != primary:
        raise ArithmeticError("Independent native incoming images differ")
    computed = ranks(archive)
    if computed!=json.loads((data/"determinant-ranks.json").read_bytes()):
        raise ArithmeticError("Original native image or quotient minor changed")
    image, quotient_tests = computed["image"]["rank"], computed["modulo_third"]["rank"]
    common = adjoint_multiplicity()
    if image!=649 or quotient_tests+common!=image:
        raise ArithmeticError("The lower and upper intersection bounds do not agree")
    return {"image_rank":image,"exact_intersection_with_all_third_jets":common,
            "exact_quotient_rank":quotient_tests,"exact_joint_rank":904+image-common,
            "image_entries":computed["entries"],"image_sha256":sha256(primary).hexdigest(),
            "image_minor":computed["image"]["determinant"],"quotient_minor":computed["modulo_third"]["determinant"],
            "adjoint":bracket_identity(),"rational_annihilators":rational_annihilators(),
            "rational_jacobi_equations":len(SEEDS)*208*104}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=HERE/"data")
    ap.add_argument("--archive",type=Path)
    ap.add_argument("--independent",type=Path)
    ap.add_argument("--write",type=Path)
    args=ap.parse_args()
    report=check(args.data,args.archive or args.data/"determinant-images.u16.gz",args.independent)
    normalized=json.loads(json.dumps(report))
    if args.write:
        if not args.independent:
            ap.error("The independent full image array is required to record a receipt")
        args.write.write_text(json.dumps(normalized,separators=(",",":"))+"\n")
    elif normalized!=json.loads((args.data/"overlap.json").read_bytes()):
        raise ArithmeticError("Published rational overlap certificate changed")
    print(json.dumps({k:v for k,v in normalized.items() if k not in ("rational_annihilators","adjoint")}))
