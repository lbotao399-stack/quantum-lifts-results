"""Isolate the source-ratio Ward equation on selected original second targets."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import sys

from flint import fmpz_mat
import numpy as np

from action import PRIME
from check_integer_rhs import terms_by_target
from eliminate import inventory, pack_relations, select
from shared_targets import read, write
from source_closure import integral_derivative, modular_derivative
from support_witness import species


def incoming_profiles(plan):
    from su3_correction_profiles_v1 import Q_letter, contents, profile
    targets = {tuple((tuple(k),n) for k,n in t["profile"]):t["index"] for t in plan["targets"]}
    edges = defaultdict(set)
    for word in contents(tuple(plan["mu"]),plan["target_length"]):
        index = targets.get(profile(word))
        if index is None:
            continue
        for j,letter in enumerate(word):
            for _,u,v in Q_letter(letter):
                following = profile(word[:j]+word[j+1:]+(u,v))
                edges[following].add(index)
    return edges


def colour_spaces():
    h = np.diag([1,1,-2])
    t = np.diag([1,-1,0])
    units = []
    for i in range(3):
        for j in range(3):
            if i != j:
                matrix = np.zeros((3,3),dtype=np.int64)
                matrix[i,j] = 1
                units.append(matrix)
    return {"H":[h],"Levi":[h,t,units[0],units[2]],"full":[h,t,*units]}


def colour_frames(assignments):
    from fortuity.full.evalg import Frame
    from fortuity.full.letters import is_ferm, letters_up_to

    letters = sorted(l for l in letters_up_to(2,2) if sum(l[:2]) <= 2)
    spaces = colour_spaces()
    native = Frame(3,1,5,[5],letters,seed=151,p=PRIME)
    exact = Frame(3,1,5,[5],letters,seed=151,p=PRIME)
    rng = np.random.default_rng(74191)
    digest = sha256()
    for l in letters:
        k = species(l)
        n = 5 if is_ferm(l) else 1
        values = np.zeros((n,3,3),dtype=np.int64)
        if k in assignments:
            basis = np.array(spaces[assignments[k]])
            values[:] = (rng.integers(-2,3,(n,len(basis))) @ basis.reshape(-1,9)).reshape(n,3,3)
        exact.L[l][1][0] = values
        native.L[l][1][0] = values % PRIME
        digest.update(values.astype("<i8").tobytes())
    return exact,native,digest.hexdigest()


def ward(package, plan):
    edges = incoming_profiles(plan)
    # At exterior degree five the derivative of target 31 has just one profile.
    outputs = [shape for shape,parents in edges.items() if 31 in parents and
               sum(n for (flavour,_),n in shape if flavour%2 == 0) == 5]
    shape, = outputs
    terminal = Counter(dict(shape))
    pairs = {}
    for i in sorted(edges[shape]):
        before = Counter({tuple(k):n for k,n in plan["targets"][i]["profile"]})
        if sum((before-terminal).values()) != 1 or sum((terminal-before).values()) != 2:
            raise ArithmeticError("An incoming profile is not a single letter split")
        pairs[i] = list((terminal-before).elements())
    terms = terms_by_target(package,2,plan)[31]
    spaces = colour_spaces()
    checks = []
    for codes in (("Levi","H","Levi","H"),("H","full","Levi","full")):
        assignments = dict(zip(((1,0),(2,0),(0,1),(0,2)),codes,strict=True))
        surviving = [i for i,(u,v) in pairs.items() if any(
            np.any(x@y-y@x) for x in spaces[assignments[u]] for y in spaces[assignments[v]])]
        exact,native,digest = colour_frames(assignments)
        value = integral_derivative(terms,plan["targets"][31]["fermions"],exact)
        residue = modular_derivative(terms,native)
        if not residue or value.numerator*pow(value.denominator,-1,PRIME)%PRIME != residue:
            raise ArithmeticError("The two native Ward evaluations disagree or vanish")
        checks.append({"species_spaces":[[list(k),v] for k,v in assignments.items()],
                       "possible_parent_targets":surviving,"frame_sha256":digest,
                       "rational_top_coefficient":str(value),"residue":residue})
    return {"terminal_profile":shape,"parent_daughter_species":[[i,*d] for i,d in pairs.items()],
            "source_terms":len(terms),"five_generator_tests":checks}


def primitive(repository, actions, plan, rhs, families):
    package = repository/"algorithms/su3_independent_prime_20261118"
    reference = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    target = next(v for v in reference["targets"] if (v["equation"],v["target"]) == (2,31))
    blocks = [b for b in inventory(package,actions,target,2,31,True) if b[1] in families]
    if [b[1] for b in blocks] != list(families):
        raise ValueError("Incomplete classical source profile list")
    indices, columns, integers, denominators, minor = select(blocks,rhs["dimension"])
    square = fmpz_mat([[row[j] for j in columns] for row in integers]).transpose()
    den, coeffs = pack_relations([[rhs["denominator"],rhs["numerators"]]],
                                 square,fmpz_mat(integers),denominators,columns)[0]
    sparse = [[i,n] for i,n in zip(indices,coeffs,strict=True) if n]
    possible = sorted(set.union(*(set(plan["sources"][j]["targets"]) for j in families)))
    return {"classical_source_profiles":families,"possible_target_profiles":possible,
            "selected_minor_order":len(indices),"selected_minor_mod_1000033":minor,
            "denominator":den,"nonzero_native_coefficients":sparse,
            "rational_target_coordinates_verified":rhs["width"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("repository","actions","out"):
        parser.add_argument("--"+argument,type=Path,required=True)
    args = parser.parse_args()
    package = args.repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    plan = read(runtime/"su3_second_correction_profiles_v1.json")
    rhs = read(Path(__file__).with_name("data")/"native-rhs/2-31.json.gz")
    result = ward(package,plan)
    result["primitives"] = [primitive(args.repository,args.actions,plan,rhs,group)
                            for group in ((38,),(41,53))]
    write(args.out,result)
    for item in result["five_generator_tests"]:
        print(item["possible_parent_targets"],item["rational_top_coefficient"],item["residue"])
    for item in result["primitives"]:
        print(item["classical_source_profiles"],item["selected_minor_order"],
              len(item["nonzero_native_coefficients"]),item["selected_minor_mod_1000033"])
