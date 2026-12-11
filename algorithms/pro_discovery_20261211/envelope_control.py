"""Tiny already-exposed ABI/import control inside the complete input policy."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
import run_trial
from characters import character_pair
from native_coefficients import backend
from edge_coefficients import coefficients
import native_pure
import numpy as np


if __name__=="__main__":
    if os.environ.get("QUANTUM_TRIAL_ENVELOPE")!="1":raise RuntimeError("The full resource/input policy is required")
    output=Path(sys.argv[1])
    os.environ["QUANTUM_NATIVE_COEFFICIENT_LIBRARY"]=str(HERE/"compiled/trace_coefficients_native.so")
    os.environ["QUANTUM_NATIVE_EDGE_LIBRARY"]=str(HERE/"compiled/pure_trace_edges.so")
    # This precise mathematical block was already used as the full lower-kernel control.
    stable=character_pair(ROOT,0,(4,4),5)[0]
    finite=character_pair(ROOT,4,(4,4),5)[0]
    if (stable,finite)!=(20,19):raise ArithmeticError("An isolated complete source character changed")
    labels=np.asarray([0,0,1],np.uint8)
    traces=np.asarray([[0,0,3]],np.uint8)
    points=np.asarray([[1,4,3]],np.uint32)
    values=np.empty((1,1),np.int64)
    _,direct=backend()
    if direct(3,3,1,1,labels,7,traces,points,values):raise ArithmeticError("Frozen direct ABI failed")
    independent=coefficients(3,((True,2),(True,1)),[((0,0,1),)],points.tolist())
    if not np.array_equal(values,independent):raise ArithmeticError("Frozen independent ABI differs")
    output.write_text(json.dumps(dict(schema="source-only-envelope-known-control-v1",passed=True,
        complete_known_dimensions=[stable,finite],exact_known_coordinate=int(values[0,0]),
        all_generic_imports_loaded=True,all_libraries_precompiled=True,
        source_manifest_inputs_only=True,score_claim=0),indent=2)+"\n")
