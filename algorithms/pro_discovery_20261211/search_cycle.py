"""Candidate-free rational cycle search on a complete native coefficient frame."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path
from random import Random
import resource
import sys
import time

from flint import fmpq_mat
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT / "algorithms/su_full_jet_census_20261206"))
import native_pure
from native_pure import Diagonal
from native_coefficients import backend as coefficient_backend
from highest_frame import word_from_json, raising
from symmetry_kernel import complete_kernel, profiles, raw_contraction


def exact_cycle(rows,expressions,actions,candidate,action):
    square=fmpq_mat([[value.get(i,0) for value in actions] for i in rows])
    right=fmpq_mat([[action.get(i,0)] for i in rows])
    solution=square.solve(right) if rows else fmpq_mat(0,1)
    residual=Counter(action)
    result=Counter(candidate)
    for j,expression in enumerate(expressions):
        coefficient=solution[j,0]
        if coefficient:
            for key,value in actions[j].items():
                residual[key]-=coefficient*value
            for key,value in expression.items():
                result[key]-=coefficient*value
    if any(residual.values()):
        raise ArithmeticError("The rational dependency fails on the complete native coordinates")
    return {key:value for key,value in result.items() if value}


class NativeCoefficients:
    def __init__(self,packet):
        self.colours = packet["colours"]
        self.length = packet["length"]
        self.height = packet["complete_finite_dimension"]
        self.points = defaultdict(list)
        self.values = {}
        for row,(content,monomial) in enumerate(packet["coefficient_functionals"]):
            key = tuple((a,b,tuple(theta)) for a,b,theta in content)
            self.points[key].append((row,monomial))

    def evaluate(self,expression):
        absent = defaultdict(list)
        for word in expression:
            if word not in self.values:
                content = tuple(sorted(letter for trace in word for letter in trace))
                absent[content].append(word)
        _,evaluate = coefficient_backend()
        for content,words in absent.items():
            if content not in self.points:
                for word in words:
                    self.values[word] = ()
                continue
            letters = sorted(set(content))
            indices = {letter:i for i,letter in enumerate(letters)}
            counts = Counter(content)
            types = tuple((True,counts[letter]) for letter in letters)
            bound = 2**len(content)*prod(factorial(multiplicity) for _,multiplicity in types)
            if bound >= 2**63 or any(theta for _,_,theta in content):
                raise ValueError("The pure native word exceeds the checked coefficient domain")
            labels = np.asarray([indices[letter] for letter in content],np.uint8)
            traces = np.asarray([[2*indices[letter]+int(j+1==len(trace))
                                  for trace in word for j,letter in enumerate(trace)]
                                 for word in words],np.uint8)
            points = self.points[content]
            samples = np.asarray([monomial for _,monomial in points],np.uint32)
            values = np.empty((len(points),len(words)),np.int64)
            if evaluate(self.colours,len(content),len(words),len(points),labels,(1<<len(content))-1,
                        traces,samples,values):
                raise ArithmeticError("A native trace coefficient is outside its input domain")
            for j,word in enumerate(words):
                self.values[word] = tuple((points[i][0],int(values[i,j])) for i in range(len(points)) if values[i,j])
        total = [0]*self.height
        for word,coefficient in expression.items():
            for row,value in self.values[word]:
                total[row] += coefficient*value
        return {row:value for row,value in enumerate(total) if value}


def run(repository,frame_path,out,maximum_trials=250000,complete_source=False):
    wall,cpu = time.monotonic_ns(),time.process_time_ns()
    frame = json.loads(frame_path.read_bytes())
    if frame["schema"]!="complete-native-pure-dotted-frame-v1" or frame["parity"]!=-1:
        raise ValueError("An authenticated complete native target frame is required")
    n = frame["colours"]
    a,b = frame["shape"]
    length = frame["length"]-1
    if length%2!=1:
        raise ValueError("This search route concerns odd-length negative-parity classes")
    su = native_pure
    diagonal = Diagonal(n,(a,b,0,0,0))
    coefficient_map = NativeCoefficients(frame)
    if complete_source:
        source_basis,source_kernel=complete_kernel(repository,su,(a,b),length,maximum_trials)
        candidates=enumerate(source_basis)
    else:
        degrees=list(profiles(a+b,length))
        random=Random(2026121100+length)
        source_kernel=dict(construction="Raw native invariant contractions retained only if they already satisfy the literal negative conjugation equation; no vector is changed by a symmetry operator.",complete_source_enumeration=False)
        def raw_candidates():
            for trial in range(maximum_trials):
                expression=raw_contraction(su,degrees[trial%len(degrees)],b,random)
                if expression and su.conjugate(expression)=={key:-value for key,value in expression.items()}:
                    if raising(su,expression):
                        raise ArithmeticError("A raw invariant contraction violates its full raising equation")
                    yield trial,expression
        candidates=raw_candidates()
    image_cache = lru_cache(maxsize=16384)(lambda word: su.differential({word:1}))
    pivots,rows,expressions,actions = [],[],[],[]
    cartan_keys,reduced_cartans = {},[]
    prime=1000003
    ignored=0
    accepted_candidates=0
    for attempt,candidate in candidates:
        accepted_candidates+=1
        derivative = Counter()
        for word,coefficient in candidate.items():
            for image,value in image_cache(word).items():
                derivative[image] += coefficient*value
        derivative = {word:value for word,value in derivative.items() if value}
        action = coefficient_map.evaluate(derivative)
        restriction = diagonal.expression(candidate)
        column = np.asarray([int(action.get(i,0))%prime for i in range(coefficient_map.height)],np.int64)
        for key in restriction:
            cartan_keys.setdefault(key,len(cartan_keys))
        cartan = np.zeros(len(cartan_keys),np.int64)
        for key,value in restriction.items():
            cartan[cartan_keys[key]] = int(value)%prime
        for pivot,basis,restricted in zip(rows,pivots,reduced_cartans,strict=True):
            if factor:=int(column[pivot]):
                column=(column-factor*basis)%prime
                cartan[:len(restricted)]=(cartan[:len(restricted)]-factor*restricted)%prime
        positions=np.flatnonzero(column)
        if positions.size:
            pivot=int(positions[0])
            inverse=pow(int(column[pivot]),-1,prime)
            rows.append(pivot)
            pivots.append((column*inverse)%prime)
            reduced_cartans.append((cartan*inverse)%prime)
            actions.append(action)
            expressions.append(candidate)
            if len(rows)%50==0:
                print(json.dumps(dict(stage="native image search",trials=attempt+1,
                                      independent_images=len(rows))),flush=True)
        elif np.any(cartan):
            trace=exact_cycle(rows,expressions,actions,candidate,action)
            full=su.differential(trace)
            if coefficient_map.evaluate(full):
                raise ArithmeticError("The rational dependency is not zero in the complete target frame")
            if raising(su,trace) or su.conjugate(trace)!={word:-value for word,value in trace.items()}:
                raise ArithmeticError("The rational trace fails its literal symmetry equations")
            restricted=diagonal.expression(trace)
            if not restricted:
                raise ArithmeticError("A nonzero modular Cartan value vanished rationally")
            packet=dict(schema="native-pure-cycle-with-complete-target-v1",
                colours=n,shape=[a,b],length=length,parity=-1,
                target_frame_sha256=sha256(frame_path.read_bytes()).hexdigest(),
                complete_target_dimension=coefficient_map.height,source_trials=attempt+1,
                source_symmetry_construction=source_kernel,
                accepted_native_candidates=accepted_candidates,
                independent_images=len(rows),ignored_Cartan_zero_dependencies=ignored,
                trace=[[word,str(value)] for word,value in sorted(trace.items())],
                literal_differential_terms=len(full),
                Cartan_coefficients=[[key,str(value)] for key,value in sorted(restricted.items())],
                wall_ns=time.monotonic_ns()-wall,processor_ns=time.process_time_ns()-cpu,
                peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                claim="A finite closed, Cartan-detected native trace. Proper-product, descendant, known-family, independent-verification and full lift obligations are separate.")
            out.write_text(json.dumps(packet,separators=(",",":"))+"\n")
            print(json.dumps({key:packet[key] for key in ("source_trials","independent_images",
                "literal_differential_terms","wall_ns")}),flush=True)
            return packet
        else:
            ignored+=1
    failure=dict(schema="retained-unseeded-native-search-failure-v1",colours=n,shape=[a,b],length=length,
        maximum_raw_trials=maximum_trials,accepted_native_candidates=accepted_candidates,
        independent_images=len(rows),ignored_Cartan_zero_dependencies=ignored,
        target_frame_sha256=sha256(frame_path.read_bytes()).hexdigest(),
        source_symmetry_construction=source_kernel,
        wall_ns=time.monotonic_ns()-wall,processor_ns=time.process_time_ns()-cpu,
        replay="The fixed generic random seed and complete source code reproduce every raw candidate in order.")
    out.with_name("search-failure.json").write_text(json.dumps(failure,indent=2)+"\n")
    raise RuntimeError("No Cartan-detected cycle was found within the fixed native trial count")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=ROOT)
    parser.add_argument("--frame",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--maximum-trials",type=int,default=250000)
    parser.add_argument("--complete-source",action="store_true")
    args=parser.parse_args()
    run(args.repository.resolve(),args.frame,args.out,args.maximum_trials,args.complete_source)
