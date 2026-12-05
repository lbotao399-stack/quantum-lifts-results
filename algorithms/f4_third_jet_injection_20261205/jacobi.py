"""Literal F4 Jacobi substitution at the registered integral quadruple."""
import argparse
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np
from flint import fmpq_mat, nmod_mat

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"f4_scalar_product_fate_20261205"))
from trace_boundaries import assignment, generators, independent

P=1009
SEED=202612071
PAIRS=tuple(combinations(range(4),2))
TRIPLES=tuple(combinations(range(4),3))


def calculate(seed=SEED):
    native=generators()
    first=assignment(seed,native)
    full=native.reshape(52,676)
    pivots=independent(full.T,P)
    inverse=fmpq_mat(full[:,pivots].tolist()).inv()
    operators=[]
    for x in first:
        brackets=(x@native-native@x).reshape(52,676)
        coords=fmpq_mat(brackets[:,pivots].tolist())*inverse
        if any(t.denominator!=1 for t in coords.entries()):
            raise ArithmeticError("The commutator left the unscaled integral colour lattice")
        rows=np.array(coords.tolist(),dtype=np.int64)
        if not np.array_equal(rows@full,brackets):
            raise ArithmeticError("Native commutator coordinates failed")
        operators.append(rows.T)
    matrix=np.zeros((4,52,6,52),dtype=np.int64)
    for a,(i,j,k) in enumerate(TRIPLES):
        for t,pair,sign in ((i,(j,k),1),(j,(i,k),-1),(k,(i,j),1)):
            matrix[a,:,PAIRS.index(pair),:]=sign*operators[t]
    matrix=matrix.reshape(208,312)
    rows=independent(matrix,P)
    cols=independent(matrix[rows].T,P)
    determinant=int(nmod_mat(matrix[rows][:,cols].tolist(),P).det())
    # The six commutator values form the next coordinate vector.
    pair_values=(np.stack([(first[i]@first[j]-first[j]@first[i]).ravel() for i,j in PAIRS]))
    coeff=fmpq_mat(pair_values[:,pivots].tolist())*inverse
    if any(c.denominator!=1 for c in coeff.entries()):
        raise ArithmeticError("Nonintegral native marked substitution")
    if np.any(matrix@np.array(coeff.tolist(),dtype=np.int64).ravel()):
        raise ArithmeticError("The native Jacobi identity failed on a colour component")
    return {"prime":P,"seed":seed,"source_rows":rows,"target_columns":cols,"rank":len(rows),
            "determinant":determinant,"jacobi_coordinates":208,"native_matrix":matrix.tolist()}


if __name__=="__main__":
    import gzip
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path)
    args=parser.parse_args()
    data=calculate()
    if args.write:
        args.write.write_bytes(gzip.compress(json.dumps(data,separators=(",",":")).encode(),mtime=0))
    elif data!=json.loads(gzip.decompress((HERE/"native.json.gz").read_bytes())):
        raise ArithmeticError("The published native Jacobi map differs")
    print(data["rank"],data["determinant"])
