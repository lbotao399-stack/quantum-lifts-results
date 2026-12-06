"""Certify the three-fermion trace identity at three colours and evaluate it at four."""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
import pickle
import sys
from types import SimpleNamespace

from flint import nmod_mat
import numpy as np

from action import PRIME, npy_digest
from check_integer_rhs import terms_by_target
from check_native_stages import source_rows
from check_projection import indices, native_digest
from eliminate import directions
from shared_targets import read, write
from source_closure import integral_derivative
from sparse_source_ward import incoming_profiles
from support_witness import integer_evaluate


def target_minor(package,plan,target):
    from g2_full_classical_screen_v1 import sector
    from native_su_projection_v1 import project
    from native_su_values_v1 import evaluate
    from su3_second_correction_map_v1 import target_frame
    from su_trace_adapter_v1 import parity_project
    path = package/"second_basis/shard0"/f"targets{target:02}"/"independent_seeds.pkl"
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != read(package/"SOURCE_MANIFEST.json")[path.relative_to(package).as_posix()]:
        raise ValueError("The native target basis changed")
    frame,_ = target_frame(plan,target)
    seeds = pickle.loads(raw)
    dim = plan["targets"][target]["dimension"]
    if len(seeds) != dim or frame.p != PRIME:
        raise ArithmeticError("Invalid basis size or native evaluation prime")
    charge = sector(tuple(plan["mu"]),plan["target_length"])
    rows = []
    for start in range(0,dim,16):
        expressions = [project(parity_project({word:1},-1),charge,PRIME) for word in seeds[start:start+16]]
        rows.extend(evaluate(expressions,frame).tolist())
    echelon,rank = nmod_mat(rows,PRIME).rref()
    cols = directions(echelon,rank)
    det = int(nmod_mat([[row[j] for j in cols] for row in rows],PRIME).det()) if rank == dim else 0
    if not det:
        raise ArithmeticError("The original rational evaluations do not separate the complete target")
    return {"target":target,"dimension":dim,"native_coordinates":frame.ncols,
            "determinant_mod_1000033":det,"selected_evaluations":cols}


def classical_support(repository,native,actions,primitive,plan):
    package = repository/"algorithms/su3_independent_prime_20261118"
    groups = primitive["classical_source_profiles"]
    if groups != [41,53]:
        raise ValueError("The two-profile primitive is required")
    coefficients = dict(primitive["nonzero_native_coefficients"])
    vector = np.zeros(77639,dtype=np.int64)
    inv = pow(primitive["denominator"],-1,PRIME)
    for i,v in coefficients.items():
        vector[i] = (v%PRIME)*inv%PRIME
    offsets = indices(package,2,"second_Q0")
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    totals = []
    exact18 = None
    for r in ref["targets"]:
        t = r["target"]
        if r["equation"] != 2 or t not in set.union(*(set(plan["sources"][s]["targets"]) for s in groups)):
            continue
        result = np.zeros(r["coordinates"],dtype=np.int64)
        for kind,s,tt,n,k,pin in r["matrices"]:
            if s not in groups or kind != "second_Q0":
                continue
            for j,block in source_rows(native,actions,2,tt,kind,s,n,k,pin):
                i = offsets[s]+j
                result = (result+vector[i:i+len(block)] @ block.astype(np.int64))%PRIME
            if t == 18:
                rows = []
                for part in sorted((actions/f"e2_t{t:02}_{kind}_{s:02}").glob("[0-9]*.json.gz")):
                    chunk = read(part)
                    if chunk["inputs"]["first"] != len(rows):
                        raise ValueError("Discontinuous rational source block")
                    rows.extend(chunk["rows"])
                if len(rows) != n or native_digest(rows,(n,k)) != pin:
                    raise ArithmeticError("The original target-18 rational frame differs")
                common = lcm(*(d for d,_ in rows))
                if exact18 is not None:
                    raise ArithmeticError("Unexpected additional source in the exact zero test")
                exact18 = [0]*k
                for i,(d,row) in enumerate(rows,offsets[s]):
                    c = coefficients.get(i,0)*(common//d)
                    exact18 = [a+c*b for a,b in zip(exact18,row,strict=True)]
        if t == 31 and npy_digest(result.astype("<u4")) != r["rhs_sha256"]:
            raise ArithmeticError("The primitive differs from the complete original direct source")
        totals.append({"target":t,"coordinates":len(result),"nonzeros_mod_1000033":int(np.count_nonzero(result)),
                       "first_coordinate_mod_1000033":int(result[0])})
    if exact18 is None or any(exact18) or {t["target"] for t in totals if t["nonzeros_mod_1000033"]}!={21,31,32}:
        raise ArithmeticError("The primitive has a different evaluated support")
    return {"rational_zero_coordinates_on_18":len(exact18),"original_target_values":totals}


def rank_four_evaluation(package,plan):
    from fortuity.full.letters import is_ferm, letters_up_to
    from fortuity.full.words import Q_expr
    from sp_full_profiles import profile

    terms = terms_by_target(package,2,plan)[31]
    denominator = lcm(*(v.denominator for v in terms.values()))
    expanded = Q_expr({w:int(c*denominator) for w,c in terms.items()})
    polynomial = {w:Fraction(n,denominator) for w,n in expanded.items()
                  if sum(is_ferm(l) for tr in w for l in tr) == 3}
    shape, = {profile(tuple(l for tr in w for l in tr)) for w in polynomial}
    parents = sorted(incoming_profiles(plan)[shape])
    if set(parents) & {21,31,32} != {31}:
        raise ArithmeticError("Another nonzero component of the primitive reaches this terminal profile")
    letters = sorted({l for w in polynomial for tr in w for l in tr})
    ids = {l:i for i,l in enumerate(letters)}
    words = [tuple(tuple(ids[l] for l in tr) for tr in w) for w in polynomial]
    rng = np.random.default_rng(37291)
    fields = []
    digest = sha256()
    for l in letters:
        odd = int(is_ferm(l))
        v = rng.integers(-2,3,(3 if odd else 1,4,4))
        v[:,range(4),range(4)] = 0
        fields.append((odd,v))
        digest.update(v.astype("<i8").tobytes())
    answer = integer_evaluate(words,list(polynomial.values()),fields,3)
    # This second evaluation applies the derivation inside each trace before
    # multiplying trace factors. All diagonal entries are identically zero.
    matrices = {}
    for l in sorted(l for l in letters_up_to(2,2) if sum(l[:2])<=2):
        odd = int(is_ferm(l))
        v = fields[ids[l]][1] if l in ids else np.zeros((3 if odd else 1,4,4),dtype=np.int64)
        matrices[l] = odd,v[None]
    direct = integral_derivative(terms,plan["targets"][31]["fermions"],
                                 SimpleNamespace(P=1,k=3,ncols=1,L=matrices))
    if not answer or direct != answer:
        raise ArithmeticError("Independent four-colour evaluation failed")
    return {"terminal_profile":shape,"incoming_target_profiles":parents,"distinct_cyclic_multitraces":len(polynomial),
            "colours":4,"exterior_generators":3,"integral_frame_sha256":digest.hexdigest(),
            "exact_top_coefficient":str(answer),"exact_product_rule_check":str(direct)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("repository","native","actions","payload","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    package = args.repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    plan = read(runtime/"su3_second_correction_profiles_v1.json")
    primitive, = [p for p in read(args.payload)["primitives"] if p["classical_source_profiles"]==[41,53]]
    result = {"classical_support":classical_support(args.repository,args.native,args.actions,primitive,plan),
              "trace_identity":rank_four_evaluation(package,plan),
              "separating_target_minors":[target_minor(package,plan,t) for t in (18,31)]}
    write(args.out,result)
    print(result["classical_support"],result["trace_identity"])
    print([(m["target"],m["dimension"],m["determinant_mod_1000033"]) for m in result["separating_target_minors"]])
