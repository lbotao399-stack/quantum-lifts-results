"""Construct a complete pure-dotted target frame from native trace coefficients.

All native jets in one rotation highest weight are retained. Completeness
requires equality with separately computed finite and stable characters.
The constructor accepts no cochain, relation matrix, chosen rank, or frame.
"""
import argparse
from collections import defaultdict
import json
from math import factorial, prod
from pathlib import Path
import resource
import sys
import time

from flint import fmpq_mat, nmod_mat
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/su_full_jet_census_20261206"))
import native_pure
from characters import character_pair
from native_coefficients import backend as direct_backend, finite_map, groups
from symmetry_kernel import complete_kernel, raising


def word_from_json(word):
    return tuple(tuple((a,b,tuple(theta)) for a,b,theta in trace) for trace in word)


def decode_rows(rows):
    return [{word_from_json(word):int(value) for word,value in row} for row in rows]


def encode_rows(rows):
    return [[[word,str(value)] for word,value in sorted(row.items())] for row in rows]


def evaluate_saved_rows(framed, saved_rows, colours):
    """All saved functionals on every declared integer trace combination."""
    _, evaluate = direct_backend()
    by_content = defaultdict(list)
    for number, (index, monomial) in enumerate(saved_rows):
        by_content[index].append((number,monomial))
    result = [[0] * (framed[0][-1].shape[1] if framed else 0) for _ in saved_rows]
    for index, named_rows in by_content.items():
        content, words, types, labels, traces, combinations = framed[index]
        length = len(content)
        bound = prod(factorial(multiplicity) for _,multiplicity in types) * 2**length
        if bound >= 2**63:
            raise OverflowError("Exact native coefficient bound exceeds int64")
        points = np.asarray([point for _,point in named_rows],np.uint32)
        values = np.empty((len(points),len(words)),np.int64)
        if evaluate(colours,length,len(words),len(points),labels,(1<<length)-1,traces,points,values):
            raise ArithmeticError("The native coefficient backend rejected its full frame")
        # Python integers retain every term even when a cochain sum exceeds int64.
        for local,(number,_) in enumerate(named_rows):
            for word in np.flatnonzero(values[local]):
                for p in range(combinations.indptr[word],combinations.indptr[word+1]):
                    column = int(combinations.indices[p])
                    result[number][column] += int(values[local,word]) * int(combinations.data[p])
    return result


def build(repository, colours, shape, length, out):
    started, cpu = time.monotonic_ns(),time.process_time_ns()
    if colours < 3 or not shape[0] >= shape[1] >= 0 or not 2 <= length <= 30:
        raise ValueError("Use SU(N), N at least three, dominant dotted degrees and length two through thirty")
    stable = character_pair(repository,0,shape,length)[0]
    finite = character_pair(repository,colours,shape,length)[0]
    print(json.dumps(dict(stage="complete characters",colours=colours,shape=shape,
                          length=length,stable=stable,finite=finite)),flush=True)
    basis,kernel_receipt = complete_kernel(repository,native_pure,shape,length)
    if len(basis) != stable:
        raise ArithmeticError("The complete native symmetry kernel has the wrong dimension")
    framed = groups(basis)
    witness = finite_map(colours,framed,finite,1000003) if finite else dict(rank=0,determinant=1,columns=[],rows=[])
    if witness["rank"] != finite:
        raise RuntimeError("The native coefficient frame does not reach its complete finite character")
    values = evaluate_saved_rows(framed,witness["rows"],colours) if finite else []
    chosen = witness["columns"]
    square = fmpq_mat([[row[column] for column in chosen] for row in values])
    determinant = square.det() if finite else 1
    if not determinant or int(determinant) % 1000003 != witness["determinant"]:
        raise ArithmeticError("The exact determinant and modular frame disagree")
    packet = dict(schema="complete-native-pure-dotted-frame-v1", colours=colours,
        shape=shape,length=length,parity=-1,complete_stable_dimension=stable,
        complete_finite_dimension=finite,complete_symmetry_kernel=kernel_receipt,
        stable_basis=encode_rows(basis),selected_columns=chosen,
        coefficient_functionals=[[framed[index][0],monomial] for index,monomial in witness["rows"]],
        complete_integer_frame=values,determinant=str(determinant),modular_witness=witness,
        literal_symmetry_equations_checked=True,wall_ns=time.monotonic_ns()-started,
        processor_ns=time.process_time_ns()-cpu,
        peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        claim="Complete native coefficient frame, with all finite-colour relations retained; no cohomology or score claim")
    out.write_text(json.dumps(packet,separators=(",",":"))+"\n")
    return packet


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=ROOT)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--shape",type=int,nargs=2,required=True)
    parser.add_argument("--length",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    build(args.repository.resolve(),args.colours,tuple(args.shape),args.length,args.out)
