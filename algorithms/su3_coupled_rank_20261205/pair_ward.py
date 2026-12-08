"""Identify all compatibility conditions of first targets 1 and 3 with one successor of Q0."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import pickle
import random
import sys

from flint import nmod_mat
import numpy as np

from eliminate import directions
from shared_targets import read, write


SUCCESSOR = (((0,1),1), ((1,0),9), ((3,1),1))


def character(mu):
    from fortuity.full.letters import is_ferm
    from g2_full_classical_screen_v1 import contents
    from sp_full_profiles import profile
    from su3_charge_dimensions_v1 import parity_parts
    rho = (2,1,0)
    values = []
    for spin in (0,1):
        for order in permutations(range(3)):
            inversions = sum(order[i] > order[j] for i in range(3) for j in range(i+1,3))
            sign = (-1)**(spin+inversions)
            shift = (mu[0]+spin,mu[1]-spin) + tuple(mu[i+2]+rho[i]-rho[order[i]] for i in range(3))
            count = 0
            for word in contents(shift,11):
                if profile(word) != SUCCESSOR:
                    continue
                mult = Counter(word)
                bosons = tuple(sorted((n for l,n in mult.items() if not is_ferm(l)), reverse=True))
                fermions = tuple(sorted((n for l,n in mult.items() if is_ferm(l)), reverse=True))
                count += parity_parts(bosons,fermions)[1]
            values.append(sign*count)
    return values


def minor(rows, prime, selected=None):
    M = nmod_mat(rows,prime)
    if selected is None:
        rr, rank = M.transpose().rref()
        take = directions(rr,rank)
        chosen = nmod_mat([rows[i] for i in take],prime)
        rc, _ = chosen.rref()
        cols = directions(rc,rank)
    else:
        take, cols = selected["rows"],selected["columns"]
        rank = M.rank()
    det = int(nmod_mat([[rows[i][j] for j in cols] for i in take],prime).det())
    if not det or rank != len(take) or len(cols) != rank:
        raise ArithmeticError("The native successor minor failed")
    return {"rank":rank,"rows":take,"columns":cols,"determinant":det}


def calculate(repository):
    package = repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    import su_trace_adapter_v1 as alg
    from native_su_projection_v1 import project
    from native_su_values_v1 import evaluate
    from native_su_profile_derivation_v1 import evaluate as differentiate_frame
    from sp_full_profiles import profile
    from su3_stream_rank_v3 import random_word
    from g2_full_classical_screen_v1 import contents, sector
    from fortuity.full.evalg import Frame
    from fortuity.full.letters import letters_up_to, Q_letter
    plan = read(runtime/"su3_correction_profiles_v1.json")
    mu = tuple(plan["mu"])
    shapes = [tuple((tuple(k),n) for k,n in row["profile"]) for row in plan["targets"]]
    parents = set()
    for content in contents(mu,10):
        shape = profile(content)
        if shape not in shapes:
            continue
        for j, l in enumerate(content):
            if any(profile(content[:j]+(a,b)+content[j+1:]) == SUCCESSOR for _,a,b in Q_letter(l)):
                parents.add(shapes.index(shape))
    if parents != {1,3}:
        raise ArithmeticError("Another original profile enters this Ward equation")
    weights = character(mu)
    shared_indices = read(Path(__file__).with_name("data")/"solution-1-1.json")["pivot_variables"]
    selected = set(shared_indices)
    catalogue = {}
    offset = 0
    manifest = read(package/"SOURCE_MANIFEST.json")
    for s in plan["sources"]:
        ids = [i for i in range(offset,offset+s["dimension"]) if i in selected]
        if ids:
            path = package/"first_basis"/f'profile{s["index"]:02}'/"independent_seeds.pkl"
            raw = path.read_bytes()
            if sha256(raw).hexdigest() != manifest[path.relative_to(package).as_posix()]:
                raise ValueError("The native pivot recipes changed")
            words = pickle.loads(raw)
            catalogue.update((i,words[i-offset]) for i in ids)
        offset += s["dimension"]
    shared = [catalogue[i] for i in shared_indices]
    choices = [c for c in contents(mu,10) if profile(c) == shapes[3]]
    rng = random.Random(1205143)
    direct, seen = [], set()
    while len(direct) < 192:
        word = random_word(rng.choice(choices),rng,6)
        if word and word not in seen:
            seen.add(word)
            direct.append(word)
    letters = sorted(l for l in letters_up_to(2,2) if sum(l[:2]) <= 2)
    large = Frame(3,160,1,[1],letters,seed=9383,p=1000033)
    # Use the same integral traceless evaluation for both field reductions.
    integral = {}
    for l, (_,m) in large.L.items():
        a = m.astype(np.int64,copy=True)
        a[...,2,2] = -a[...,0,0]-a[...,1,1]
        integral[l] = a

    @lru_cache(65536)
    def shape(word):
        return profile(tuple(l for trace in word for l in trace))

    def restrict(expr, wanted):
        return {w:c for w,c in expr.items() if shape(w) == wanted}

    results = {}
    for kind, seeds, t in (("shared",shared,1),("full",direct,3)):
        primes = {}
        for prime in (1000033,1000003):
            frame = Frame(3,160,1,[1],letters,seed=9383,p=prime)
            for l,a in integral.items():
                frame.L[l][1][:] = a % prime
            rows = []
            for start in range(0,len(seeds),8):
                before, after = [], []
                for seed in seeds[start:start+8]:
                    expr = alg.parity_project({seed:1},-1)
                    if kind == "shared":
                        first = alg.differential(expr)
                        expr = restrict(first,shapes[1])
                    before.append(project(expr,sector(mu,10),prime))
                    if prime == 1000033:
                        final = restrict(alg.differential(expr),SUCCESSOR)
                        if kind == "shared":
                            opposite = restrict(alg.differential(restrict(first,shapes[3])),SUCCESSOR)
                            if final != {w:-c for w,c in opposite.items()}:
                                raise ArithmeticError("The two unprojected classical paths do not cancel")
                        after.append(project(final,sector(mu,11),prime))
                images = differentiate_frame(before,frame,shapes[t],SUCCESSOR)
                if after and not np.array_equal(images,evaluate(after,frame)):
                    raise ArithmeticError("Forward trace expansion and the native matrix derivative differ")
                rows.extend(images.tolist())
            chosen = minor(rows,prime,primes.get("1000033"))
            primes[str(prime)] = chosen
        results[kind] = {"input_words":len(seeds),"evaluations_each":160,"minors":primes}
    if results["full"]["minors"]["1000033"]["rank"] != sum(weights):
        raise ArithmeticError("The classical map does not exhaust the successor character")
    return {"parents":sorted(parents),"successor":SUCCESSOR,"signed_character_terms":weights,"dimension":sum(weights),
            "target_dimensions":[plan["targets"][t]["dimension"] for t in sorted(parents)],"images":results}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    result=calculate(a.repository.resolve())
    if a.write:
        write(a.write,result)
    print(json.dumps({k:v for k,v in result.items() if k!="images"},indent=2))
    for key,image in result["images"].items():
        print(key,[(p,v["rank"],v["determinant"]) for p,v in image["minors"].items()])
