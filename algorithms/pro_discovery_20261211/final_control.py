"""Replay the already-exposed complete control against the final native ABI."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
from highest_frame import decode_rows,word_from_json
import native_pure
from search_cycle import NativeCoefficients
from native_coefficients import backend as direct_backend
from edge_coefficients import backend as independent_backend
from review_frame import run as independent_review


def run(frame_path,cycle_path):
    wall,cpu=time.monotonic_ns(),time.process_time_ns()
    frame=json.loads(frame_path.read_bytes());cycle=json.loads(cycle_path.read_bytes())
    if frame["colours"]!=4 or frame["shape"]!=[6,6] or frame["length"]!=10:
        raise ValueError("Only the already-exposed known full control is permitted")
    basis=decode_rows(frame["stable_basis"])
    coordinate=NativeCoefficients(frame)
    columns=[coordinate.evaluate(expression) for expression in basis]
    values=[[column.get(row,0) for column in columns] for row in range(frame["complete_finite_dimension"])]
    if values!=frame["complete_integer_frame"]:
        raise ArithmeticError("The final32-bit native ABI changes a complete integer frame entry")
    expression={word_from_json(word):fmpq(value) for word,value in cycle["trace"]}
    derivative=native_pure.differential(expression)
    if len(derivative)!=cycle["literal_differential_terms"] or native_pure.differential(derivative) or coordinate.evaluate(derivative):
        raise ArithmeticError("The final literal native differential changed the full known cycle")
    diagonal=native_pure.Diagonal(4,(6,6,0,0,0))
    polynomial=diagonal.expression(expression)
    expected={tuple(key):fmpq(value) for key,value in cycle["Cartan_coefficients"]}
    if not polynomial or polynomial!=expected:
        raise ArithmeticError("The final native Cartan polynomial changed")
    reviewed=independent_review(frame_path,cycle_path)
    direct,_=direct_backend();independent,_=independent_backend()
    direct_path=direct if isinstance(direct,Path) else Path(direct.name)/"trace_coefficients.so"
    independent_path=independent if isinstance(independent,Path) else Path(independent.name)/"pure_trace_edges.so"
    return dict(schema="final-native-ABI-complete-known-control-v1",passed=True,
        frame_sha256=sha256(frame_path.read_bytes()).hexdigest(),cycle_sha256=sha256(cycle_path.read_bytes()).hexdigest(),
        complete_exact_frame_coordinates=len(values)*len(basis),native_cycle_terms=len(expression),
        literal_derivative_terms=len(derivative),Cartan_coefficients=len(polynomial),independent_review=reviewed,
        wall_ns=time.monotonic_ns()-wall,processor_ns=time.process_time_ns()-cpu,
        peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        library_sha256={"trace_coefficients_native.so":sha256(direct_path.read_bytes()).hexdigest(),
                        "pure_trace_edges.so":sha256(independent_path.read_bytes()).hexdigest()},
        source_sha256={path.name:sha256(path.read_bytes()).hexdigest() for path in HERE.iterdir()
                       if path.is_file() and path.suffix in (".py",".cpp")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame",type=Path,required=True)
    parser.add_argument("--cycle",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(run(args.frame,args.cycle),indent=2)+"\n")
