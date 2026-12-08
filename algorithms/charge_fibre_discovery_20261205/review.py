"""Weyl dimensions, independent colour frames, trace operations and a rank check of every page."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq_mat
import numpy as np

from cochains import as_word
from filtered import columns, join, sub, unpacked


def sign(seq):
    return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def character_product(f,g):
    out = Counter()
    for x,u in f.items():
        for y,v in g.items():
            out[add(x,y)] += u*v
    return out


@cache
def power_character(n, count, odd):
    zero = (0,)*n
    adjoint = [zero]*(n-1) + [tuple(int(k==i)-int(k==j) for k in range(n))
        for i in range(n) for j in range(n) if i!=j]
    powers = [Counter({zero:1})]+[Counter() for _ in range(count)]
    for weight in adjoint:
        degrees = range(count,0,-1) if odd else range(1,count+1)
        for degree in degrees:
            for known,m in powers[degree-1].items():
                powers[degree][add(known,weight)] += m
    return powers[-1]


@cache
def multiplicity(n, profile):
    weights = Counter({(0,)*n:1})
    for count,odd in profile:
        weights = character_product(weights,power_character(n,count,odd))
    return sum(sign(p)*weights[tuple(p[i]-i for i in range(n))] for p in permutations(range(n)))


@cache
def stable_dimension(profile):
    size = sum(m for m,_ in profile)
    cycles = [p for p in permutations(range(size)) if all(i!=j for i,j in enumerate(p))]
    groups, start = [],0
    for count,odd in profile:
        groups.append([(p,sign(p) if odd else 1) for p in permutations(range(start,start+count))])
        start += count
    total = 0
    for blocks in product(*groups):
        perm = tuple(i for part,_ in blocks for i in part)
        total += prod(s for _,s in blocks)*sum(all(perm[q[i]]==q[perm[i]] for i in range(size)) for q in cycles)
    value,remainder = divmod(total,prod(factorial(n) for n,_ in profile))
    if remainder:
        raise ArithmeticError("Signed orbit count is fractional")
    return value


def contents(mu):
    alphabet = []
    for a,b in product(range(mu[0]+1),range(mu[1]+1)):
        for length in range(4):
            for theta in combinations(range(3),length):
                weight = (a,b,*(int(i in theta) for i in range(3)))
                if any(weight) and all(x<=y for x,y in zip(weight,mu,strict=True)):
                    alphabet.append(((a,b,theta),weight))
    def visit(start,remaining,chosen):
        if not any(remaining):
            yield tuple(sorted(chosen))
            return
        for i in range(start,len(alphabet)):
            letter,weight = alphabet[i]
            after = tuple(x-y for x,y in zip(remaining,weight,strict=True))
            if min(after)>=0:
                yield from visit(i,after,chosen+(letter,))
    yield from visit(0,mu,())


def independent_frame(n,content,words,basis,coordinates,seed):
    letters = sorted(set(content))
    copies = {l:(content.count(l) if len(l[2])%2==0 else 1) for l in letters}
    slots = [(l,j) for l in letters for j in range(copies[l])]
    nums = {s:i for i,s in enumerate(slots)}
    expansions = []
    for word in words:
        terms = []
        for assign in product(*(permutations(range(copies[l])) if len(l[2])%2==0 else [(0,)] for l in letters)):
            labels = {l:iter(p) for l,p in zip(letters,assign,strict=True)}
            traces,odd = [],[]
            for tr in word:
                indices = []
                for l in tr:
                    index = nums[l,next(labels[l]) if len(l[2])%2==0 else 0]
                    indices.append(index)
                    if len(l[2])%2==0:
                        odd.append(index)
                traces.append(tuple(indices))
            terms.append((sign(odd),traces))
        expansions.append(terms)
    rng = np.random.default_rng(seed)
    rows = []
    rank = len(basis)
    wide = (2*n*(n-1))**len(content) >= 2**63
    for attempt in range(8):
        for _ in range(max(2,rank+1) if not attempt else 4):
            fields = []
            for slot in slots:
                m = rng.integers(-2,3,size=(n,n),dtype=np.int64)
                m[-1,-1] = -int(np.trace(m[:-1,:-1]))
                fields.append(m.astype(object) if wide else m)
            @cache
            def trace(tr):
                x = fields[tr[0]]
                for i in tr[1:]:
                    x = x@fields[i]
                return int(np.trace(x))
            rows.append([sum(s*prod(trace(tr) for tr in ts) for s,ts in terms) for terms in expansions])
        evaluations = fmpq_mat(rows)
        chosen = columns(evaluations,basis)
        if chosen.rank()==rank:
            break
    else:
        raise ArithmeticError("The independent integer frame did not separate all cochains")
    if chosen*coordinates!=evaluations:
        raise ArithmeticError("A rational relation fails the independent traceless-colour frame")
    return len(rows)


def load_data(path):
    obj = json.loads(gzip.decompress(path.read_bytes()))
    encoded = (json.dumps(obj["body"],sort_keys=True,separators=(",",":"))+"\n").encode()
    if obj["sha256"]!=sha256(encoded).hexdigest() or obj["body"]["key"]+".json.gz"!=path.name:
        raise ValueError("Corrupt checkpoint: "+path.name)
    return obj["body"]["data"]


def read_spaces(folder,result,n):
    blocks, reviews = {},[]
    for grade,mu in enumerate(result["grades"]):
        complete = defaultdict(set)
        for content in contents(tuple(mu)):
            complete[len(content)].add(content)
        for length in range(sum(mu)+1):
            packet = load_data(folder/f"cochains-{grade}-{length}.json.gz")
            if packet["length"]!=length or packet["charge"]!=mu:
                raise ValueError("Incorrect cochain grade")
            claimed = {tuple((a,b,tuple(t)) for a,b,t in s["content"]):s for s in packet["sectors"]}
            count=finite=frames=0
            words, basis_words, coeffs = [],[],[]
            for content in sorted(complete[length]):
                profile = tuple(sorted((m, len(l[2])%2==0) for l,m in Counter(content).items()))
                formal, actual = stable_dimension(profile),multiplicity(n,profile)
                if not formal:
                    if actual: raise ArithmeticError("An invariant is absent from the stable trace algebra")
                    continue
                s = claimed.pop(content)
                sw = [as_word(w) for w in s["words"]]
                if (len(sw)!=len(set(sw)) or len(sw)!=formal or len(s["basis"])!=actual
                        or any(tuple(sorted(l for tr in w for l in tr))!=content for w in sw)):
                    raise ArithmeticError("Independent character or signed trace count differs")
                coords = (fmpq_mat(s["coordinates"]).transpose() if actual else fmpq_mat(0,formal))
                seed = 20261205+31*n+157*grade+337*length+count
                frames += independent_frame(n,content,sw,s["basis"],coords,seed)
                words.extend(sw)
                basis_words.extend(sw[i] for i in s["basis"])
                coeffs.append((finite,count,coords))
                count+=formal
                finite+=actual
            if claimed or packet["formal"]!=count or packet["dimension"]!=finite:
                raise ArithmeticError("Unaccounted native content")
            quotient = fmpq_mat(finite,count)
            for i,j,block in coeffs:
                for u in range(block.nrows()):
                    for v in range(block.ncols()):
                        quotient[i+u,j+v] = block[u,v]
            blocks[grade,grade+length] = words,basis_words,quotient
            reviews.append({"grade":grade,"length":length,"stable":count,"finite":finite,"evaluations":frames})
    return blocks,reviews


def classical(word):
    from fortuity.full.letters import Q_letter,is_ferm
    from su_trace_adapter_v1 import canonical_multi
    out = Counter()
    odd = 0
    for i,tr in enumerate(word):
        for j,letter in enumerate(tr):
            for coefficient,left,right in Q_letter(letter):
                after = tr[:j]+(left,right)+tr[j+1:]
                s,v = canonical_multi(word[:i]+(after,)+word[i+1:])
                if s:out[v] += s*coefficient*(-1)**odd
            odd += int(is_ferm(letter))
    return {w:c for w,c in out.items() if c}


def review(folder,repository):
    from su_trace_adapter_v1 import canonical
    from su_quantum_integer_v1 import reference
    result=json.loads((folder/"result.json").read_bytes())
    n=int(result["group"][3:-1])
    mu=result["charge"]
    grades=[[mu[0]+i,mu[1]+i,*(c-i for c in mu[2:])] for i in range(-min(mu[:2]),min(mu[2:])+1)]
    if grades!=result["grades"] or len(grades)-1!=result["maximum_order"]:
        raise ValueError("Incomplete charge bounds")
    spaces,counts = read_spaces(folder,result,n)
    G=len(grades)
    D=sum(grades[0])
    empty = ([],[],fmpq_mat(0,0))
    limits={}
    for d in range(-1,D+3):
        limits[d]=[0]
        for g in range(G):
            limits[d].append(limits[d][-1]+len(spaces.get((g,d),empty)[1]))
    maps={d:fmpq_mat(limits[d+1][-1],limits[d][-1]) for d in range(-1,D+2)}
    native_entries=0
    classical_formal={}
    raw=[0]*G
    for (g,d),(words,basis,quotient) in spaces.items():
        if not words:continue
        for k in range(G-g):
            target,_,after=spaces.get((g+k,d+1),empty)
            index={w:i for i,w in enumerate(target)}
            direct=fmpq_mat(len(target),len(words))
            for j,w in enumerate(words):
                image=classical(w) if k==0 else canonical(reference({w:1},k,n)) if sum(map(len,w))>=k+1 else {}
                for v,c in image.items():direct[index[v],j]=str(c)
            data=load_data(folder/f"Q{k}-{g}-{d-g}.json.gz")
            finite=unpacked(data["finite"])
            if direct!=unpacked(data["formal"]) or after*direct!=finite*quotient:
                raise ArithmeticError("Independent trace operation disagrees with the original map")
            if k==0:classical_formal[g,d]=direct
            for i in range(finite.nrows()):
                for j in range(finite.ncols()):
                    maps[d][limits[d+1][g+k]+i,limits[d][g]+j]=finite[i,j]
            native_entries+=direct.nrows()*direct.ncols()
            raw[k]+=finite.rank()
    for d in range(D+1):
        if (maps[d+1]*maps[d]).rank(): raise ArithmeticError("Nonzero squared differential")
    expected_spaces={(g,d) for (g,d),(_,basis,_) in spaces.items() if basis}
    if [p["page"] for p in result["pages"]]!=list(range(1,G+1)):
        raise ArithmeticError("Incomplete page inventory")
    if [(v["grade"],v["length"],v["formal"],v["finite"]) for v in result["cochains"]]!=[
            (v["grade"],v["length"],v["stable"],v["finite"]) for v in counts]:
        raise ArithmeticError("Incomplete cochain inventory")
    paired=0
    for page in result["pages"]:
        k=page["page"]
        indexed={(x["grade"],x["degree"]):x for x in page["spaces"]}
        if indexed.keys()!=expected_spaces or len(indexed)!=len(page["spaces"]):
            raise ArithmeticError("Incomplete filtered space inventory")
        for x in page["spaces"]:
            d,g=x["degree"],x["grade"]
            end=min(G,g+k)
            start=max(0,g+1-k)
            width=limits[d][g+1]-limits[d][g]
            rows=range(limits[d+1][g],limits[d+1][end])
            cols=range(limits[d][g],limits[d][end])
            full=sub(maps[d],rows,cols)
            tail=sub(maps[d],rows,range(limits[d][g+1],limits[d][end]))
            prev=range(limits[d-1][start],limits[d-1][g+1])
            stack=sub(maps[d-1],range(limits[d][start],limits[d][g+1]),prev)
            lower=sub(maps[d-1],range(limits[d][start],limits[d][g]),prev)
            z=width-full.rank()+tail.rank()
            b=stack.rank()-lower.rank()
            if (z,b,z-b)!=(x["cycles"],x["boundaries"],x["classes"]):
                raise ArithmeticError("Rank difference contradicts the reported page")
            lifts=unpacked(x["class_lifts"])
            homogeneous=unpacked(x["coupled_homogeneous"])
            boundaries=unpacked(x["boundary_basis"])
            reps=unpacked(x["class_representatives"])
            duals=unpacked(x["page_duals"])
            padded=fmpq_mat(stack.nrows(),boundaries.ncols())
            for i in range(width):
                for j in range(boundaries.ncols()):
                    padded[lower.nrows()+i,j]=boundaries[i,j]
            identity=fmpq_mat(z-b,z-b)
            for i in range(z-b):identity[i,i]=1
            if (join(stack,padded).rank()!=stack.rank() or boundaries.rank()!=b
                    or homogeneous.rank()!=full.ncols()-full.rank() or (full*homogeneous).rank()
                    or (full*lifts).rank() or sub(lifts,range(width),range(x["classes"]))!=reps
                    or (duals*boundaries).rank() or duals*reps!=identity):
                raise ArithmeticError("A correction, boundary, or evaluating covector fails")
            dest=indexed.get((g+k,d+1))
            if dest:
                delta=sub(maps[d],range(limits[d+1][g+k],limits[d+1][g+k+1]),cols)*lifts
                predicted=unpacked(dest["page_duals"])*delta
            else:
                predicted=fmpq_mat(0,reps.ncols())
            if predicted!=unpacked(x["induced"]) or predicted.rank()!=x["outgoing_rank"]:
                raise ArithmeticError("Induced operation disagrees with the native correction")
            paired+=duals.nrows()*(boundaries.ncols()+reps.ncols())
    first={(x["grade"],x["degree"]):x for x in result["pages"][0]["spaces"]}
    for row in result["cochains"]:
        g,d=row["grade"],row["grade"]+row["length"]
        if (g,d) not in expected_spaces:
            if row["stable_image"] or row["fortuitous_quotient"]:raise ArithmeticError("Class in an empty cochain")
            continue
        formal=classical_formal[g,d]
        projection=spaces[g,d][2]
        stacked=join(formal.transpose(),projection.transpose()).transpose()
        boundary=unpacked(first[g,d]["boundary_basis"])
        stable=unpacked(row["stable_cycles_in_finite_cochains"])
        def pad(m):
            return join(fmpq_mat(m.ncols(),formal.nrows()),m.transpose()).transpose()
        full=stacked.rank()
        stable_dim=full-formal.rank()
        stable_cohomology=join(stacked,pad(boundary)).rank()-formal.rank()-boundary.rank()
        if (stable.rank()!=stable_dim or join(stacked,pad(stable)).rank()!=full
                or row["stable_image"]!=stable_cohomology
                or row["fortuitous_quotient"]!=first[g,d]["classes"]-stable_cohomology):
            raise ArithmeticError("Stable-cycle image or finite-rank quotient differs")
    return {"group":result["group"],"charge":mu,"character_and_frame_checks":counts,
            "native_formal_matrix_entries":native_entries,"sum_of_native_block_ranks_by_order":raw,
            "independent_page_pairings":paired,"pages":[sum(x["classes"] for x in p["spaces"]) for p in result["pages"]],
            "result_sha256":sha256((folder/"result.json").read_bytes()).hexdigest()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repository","folder","out"):p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args()
    runtime=args.repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    report=review(args.folder,args.repository)
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["group"],report["pages"],report["sum_of_native_block_ranks_by_order"])
