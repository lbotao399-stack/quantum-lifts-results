"""Check the localized Ward tests by expanding the complete trace differential."""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import sys

import numpy as np

from action import ExactFrame
from check_integer_rhs import terms_by_target
from check_projection import indices, native_digest
from shared_targets import read, write
from sparse_source_ward import colour_frames
from support_witness import integer_evaluate, species


def verify_ward(package,plan,payload):
    from fortuity.full.letters import Q_letter, is_ferm, letters_up_to
    from fortuity.full.words import Q_expr
    from fortuity.hwcoh.evalg import table
    from sp_full_profiles import profile

    terms = terms_by_target(package,2,plan)[31]
    denominator = lcm(*(c.denominator for c in terms.values()))
    expanded = Q_expr({w:int(c*denominator) for w,c in terms.items()})
    top = {w:Fraction(n,denominator) for w,n in expanded.items()
           if sum(is_ferm(l) for trace in w for l in trace) == 5}
    target_shape = tuple((tuple(k),n) for k,n in payload["terminal_profile"])
    if {profile(tuple(l for tr in w for l in tr)) for w in top} != {target_shape}:
        raise ArithmeticError("The literal trace expansion has a different terminal profile")
    shape = Counter(dict(target_shape))
    all_letters = list(letters_up_to(*plan["mu"][:2]))
    receipts = []
    for case in payload["five_generator_tests"]:
        exact,_,pin = colour_frames({tuple(k):v for k,v in case["species_spaces"]})
        if pin != case["frame_sha256"]:
            raise ValueError("The integral colour assignment has changed")
        ids = {l:i for i,l in enumerate(sorted(exact.L))}
        fields = [(int(is_ferm(l)),exact.L[l][1][0]) for l in ids]
        encoded = [tuple(tuple(ids[l] for l in tr) for tr in w) for w in top]
        value = integer_evaluate(encoded,list(top.values()),fields,5)
        if value != Fraction(case["rational_top_coefficient"]) or not value:
            raise ArithmeticError("The complete Ward polynomial gives a different coefficient")
        # Test the signed native Q_letter products themselves on every possible
        # incoming letter, including Taylor degrees outside the nonzero frame.
        matrices = ExactFrame(exact,table)
        active = []
        tested = 0
        for t in plan["targets"]:
            before = Counter({tuple(k):n for k,n in t["profile"]})
            possible = False
            for l in all_letters:
                if not before[species(l)]:
                    continue
                total = None
                for weight,u,v in Q_letter(l):
                    following = before.copy()
                    following[species(l)] -= 1
                    following[species(u)] += 1
                    following[species(v)] += 1
                    if +following != shape or u not in exact.L or v not in exact.L:
                        continue
                    _,matrix = matrices.multiply(matrices.letters[u],matrices.letters[v],np.matmul,2)
                    total = weight*matrix if total is None else total+weight*matrix
                if total is not None:
                    tested += 1
                    possible |= bool(np.any(total))
            if possible:
                active.append(t["index"])
        if active != case["possible_parent_targets"] or len(plan["targets"]) != 37:
            raise ArithmeticError("The directly evaluated parent inventory differs")
        receipts.append({"possible_parent_targets":active,"targets_checked":len(plan["targets"]),
                         "parent_letter_tests":tested,"rational_coefficient":str(value)})
    return {"unexpanded_source_terms":len(terms),"expanded_terms":len(expanded),
            "five_generator_terms":len(top),"direct_checks":receipts}


def verify_primitives(repository,actions,plan,packet):
    from su3_correction_profiles_v1 import contents,profile,Q_letter
    package = repository/"algorithms/su3_independent_prime_20261118"
    refs = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    manifest = next(r for r in refs["targets"] if (r["equation"],r["target"])==(2,31))
    offsets = indices(package,2,"second_Q0")
    formal = {tuple((tuple(k),n) for k,n in t["profile"]):t["index"] for t in plan["targets"]}
    source_types = {tuple((tuple(k),n) for k,n in s["profile"]):s["index"] for s in plan["sources"]}
    rhs = read(Path(__file__).with_name("data")/"native-rhs/2-31.json.gz")
    active_sources = {s for item in packet["primitives"] for s in item["classical_source_profiles"]}
    following = {s:set() for s in active_sources}
    for word in contents(tuple(plan["mu"]),plan["source_length"]):
        s = source_types.get(profile(word))
        if s not in following:
            continue
        for j,l in enumerate(word):
            for _,u,v in Q_letter(l):
                t = formal.get(profile(word[:j]+word[j+1:]+(u,v)))
                if t is not None:
                    following[s].add(t)
    results = []
    for item in packet["primitives"]:
        groups = item["classical_source_profiles"]
        allowed = set.union(*(following[s] for s in groups))
        if sorted(allowed) != item["possible_target_profiles"]:
            raise ArithmeticError("The primitive has a different native charge support")
        coeffs = dict(item["nonzero_native_coefficients"])
        den = item["denominator"]
        if den <= 0 or gcd(den,*coeffs.values()) != 1 or len(coeffs) != len(item["nonzero_native_coefficients"]):
            raise ValueError("Malformed rational coefficient vector")
        rows = {}
        for kind,s,t,n,width,pin in manifest["matrices"]:
            if kind != "second_Q0" or s not in groups:
                continue
            native = []
            for f in sorted((actions/f"e2_t31_second_Q0_{s:02}").glob("[0-9]*.json.gz")):
                batch = read(f)
                if batch["inputs"]["first"] != len(native):
                    raise ValueError("The unreduced rational action is not consecutive")
                native.extend(batch["rows"])
            if len(native) != n or native_digest(native,(n,width)) != pin:
                raise ArithmeticError("The independent native action digest differs")
            rows.update((i,row) for i,row in enumerate(native,offsets[s]) if i in coeffs)
        if set(rows) != set(coeffs):
            raise ValueError("A coefficient is outside the prescribed native profiles")
        multiple = lcm(rhs["denominator"],*(d for d,_ in rows.values()))
        residual = [-(multiple//rhs["denominator"])*den*v for v in rhs["numerators"]]
        for i,(d,row) in rows.items():
            factor = (multiple//d)*coeffs[i]
            residual = [a+factor*b for a,b in zip(residual,row,strict=True)]
        if any(residual):
            raise ArithmeticError("The primitive fails an original rational target coordinate")
        results.append({"classical_sources":groups,"nonzero_native_coefficients":len(coeffs),
                        "possible_targets":sorted(allowed),"exact_zero_residuals":len(residual)})
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","actions","payload","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    package = args.repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    plan = read(runtime/"su3_second_correction_profiles_v1.json")
    packet = read(args.payload)
    report = verify_ward(package,plan,packet)
    report["primitives"] = verify_primitives(args.repository,args.actions,plan,packet)
    write(args.out,report)
    print(report)
