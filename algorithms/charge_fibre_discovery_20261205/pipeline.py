"""Generate finite-colour cochains and solve the quantum corrections from the group and charges."""
import argparse
import fcntl
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from flint import fmpq_mat

from cochains import Space, cochain
from filtered import columns, join, kernel, packed, spectral_pages, unpacked


def encoded(value):
    return (json.dumps(value,sort_keys=True,separators=(",",":"))+"\n").encode()


def save(path, raw):
    tmp = path.with_name(path.name+".writing")
    tmp.write_bytes(raw)
    tmp.replace(path)


def step(out, key, contract, calculate):
    path = out/(key+".json.gz")
    if path.exists():
        envelope = json.loads(gzip.decompress(path.read_bytes()))
        body = envelope["body"]
        if (body["contract"] != contract or body["key"] != key or
                sha256(encoded(body)).hexdigest() != envelope["sha256"]):
            raise ValueError("Checkpoint failed its input or payload verification: "+key)
        return body["data"]
    body = {"key":key,"contract":contract,"data":calculate()}
    save(path,gzip.compress(encoded({"body":body,"sha256":sha256(encoded(body)).hexdigest()}),mtime=0))
    print(key,flush=True)
    return body["data"]


def frame(repository):
    package = repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    manifest_bytes = (package/"SOURCE_MANIFEST.json").read_bytes()
    if sha256(manifest_bytes).hexdigest() != "3cd48eea41430f6cd08449f651f729db8125417ce04b1d6b8dbd6f4b77867149":
        raise ValueError("The immutable native source manifest differs")
    manifest = json.loads(manifest_bytes)
    required = {"su_trace_adapter_v1.py","su_quantum_integer_v1.py","su_quantum_integer_v1.cpp",
                "g2_full_classical_screen_v1.py","sp_environment.py","full_extremal.py",
                "q1d_exact.py","q2d_exact.py"}
    paths = [package/k for k in manifest if Path(k).name in required or k.endswith(("/full/letters.py","/full/words.py"))]
    if required - {p.name for p in paths}:
        raise ValueError("A native operation is absent from the source manifest")
    for path in paths:
        if sha256(path.read_bytes()).hexdigest() != manifest[path.relative_to(package).as_posix()]:
            raise ValueError("Changed native package input "+str(path))
    sys.path.insert(0,str(runtime))
    import sp_environment
    return sha256(encoded(manifest)).hexdigest()


def action(source, target, order, group, implementation):
    from su_trace_adapter_v1 import canonical, differential
    from su_quantum_integer_v1 import act, reference
    formal = fmpq_mat(len(target.all_words), len(source.all_words))
    for j, word in enumerate(source.all_words):
        if sum(map(len,word)) < order+1:
            continue
        expression = {word:1}
        if order == 0:
            image = differential(expression)
        elif implementation == "native":
            image = canonical(act(expression,order,group))
        else:
            image = canonical(reference(expression,order,group))
        for w, c in image.items():
            if w not in target.index:
                raise ArithmeticError(f"Q{order} left its complete formal space")
            formal[target.index[w],j] = str(c)
    projected = target.quotient()*formal
    finite = columns(projected, [source.index[w] for w in source.basis])
    if finite*source.quotient() != projected:
        raise ArithmeticError(f"Q{order} fails a finite-colour relation")
    return {"formal":packed(formal),"finite":packed(finite)}


def grade_chain(charge):
    backwards = min(charge[:2])
    base = [charge[0]-backwards,charge[1]-backwards,*[c+backwards for c in charge[2:]]]
    return [[base[0]+i,base[1]+i,*[v-i for v in base[2:]]] for i in range(min(base[2:])+1)]


def run(repository, group, charge, out, implementation):
    match = re.fullmatch(r"SU\(([1-9][0-9]*)\)",group)
    if not match or int(match.group(1)) < 3 or len(charge)!=5 or min(charge)<0:
        raise ValueError("Supply SU(N), N at least three, and five nonnegative Taylor degrees")
    rank = int(match.group(1))
    charges = grade_chain(charge)
    cutoff = len(charges)-1
    if cutoff>2:
        result={"status":"unknown","group":group,"charge":charge,"grades":charges,
                "required_orders":list(range(cutoff+1)),"available_orders":[0,1,2]}
        save(out/"result.json",encoded(result))
        return result
    code = {name:sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("pipeline.py","cochains.py","filtered.py")}
    contract = {"group":group,"charge":charge,"grades":charges,"kernel_manifest":frame(repository),
                "code":code,"implementation":implementation}
    spaces, records, arrows = {}, [], {}
    grades = len(charges)
    maximum = sum(charges[0])
    empty = Space({"sectors":[]})
    for g,mu in enumerate(charges):
        for length in range(sum(mu)+1):
            key = f"cochains-{g}-{length}"
            block = step(out,key,contract,lambda:cochain(rank,mu,length))
            spaces[g,length+g] = Space(block)
            records.append({"grade":g,"length":length,"formal":block["formal"],"finite":block["dimension"],
                            "relations":block["formal"]-block["dimension"],"cochains":key})
    for (g,deg),source in sorted(spaces.items()):
        if not source.all_words:
            continue
        for order in range(grades-g):
            target = spaces.get((g+order,deg+1),empty)
            key = f"Q{order}-{g}-{deg-g}"
            data = step(out,key,contract,lambda:action(source,target,order,rank,implementation))
            arrows[order,g,deg] = tuple(unpacked(data[k]) for k in ("formal","finite"))

    offsets = {}
    for deg in range(-1,maximum+3):
        bounds = [0]
        for g in range(grades):
            bounds.append(bounds[-1]+len(spaces.get((g,deg),empty).basis))
        offsets[deg] = bounds
    matrices = {n:fmpq_mat(offsets[n+1][-1],offsets[n][-1]) for n in range(-1,maximum+2)}
    for (order,g,n),(_,block) in arrows.items():
        for i in range(block.nrows()):
            for j in range(block.ncols()):
                matrices[n][offsets[n+1][g+order]+i,offsets[n][g]+j] = block[i,j]
    pages = spectral_pages(matrices,offsets,maximum,grades)
    class_rows = {(v["grade"],v["degree"]):v for v in pages[0]["spaces"]}
    for row in records:
        g,deg = row["grade"],row["length"]+row["grade"]
        if not row["finite"]:
            row.update(stable_image=0,fortuitous_quotient=0)
            continue
        entry = class_rows[g,deg]
        stable_cycles = kernel(arrows[0,g,deg][0])
        projected = spaces[g,deg].quotient()*stable_cycles
        boundaries = unpacked(entry["boundary_basis"])
        stable_image = join(boundaries,projected).rank()-entry["boundaries"]
        row["stable_image"] = stable_image
        row["fortuitous_quotient"] = entry["classes"]-stable_image
        row["stable_cycles_in_finite_cochains"] = packed(projected)
    result = {"status":"complete","group":group,"charge":charge,"grades":charges,
              "requested_grade":charges.index(charge),"maximum_order":cutoff,"cochains":records,"pages":pages}
    save(out/"result.json",encoded(result))
    print("verified",group,charge,sha256(encoded(result)).hexdigest(),flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--group",required=True)
    parser.add_argument("--charge",type=int,nargs=5,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--implementation",choices=("native","trace"),default="native")
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/"run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        run(args.repository.resolve(),args.group,args.charge,args.out,args.implementation)
