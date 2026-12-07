"""Propagate verified Cartan kernel bounds through polarized Taylor slots and count the surviving classes."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import SOURCE_BLOBS
from cartan_taylor import tested_axes
from frontier import CUTOFFS, blocks
from review_cartan_target_ranks import review
from review_orbit_level import THEOREM_SHA256
from review_schur_census import coefficients
from schur_characters import branching


def contents(path):
    return json.loads(path.read_bytes())


def archive_weights(repository, data, path, n, replay, colour_method="antisymmetrizer"):
    weights = set()
    with ZipFile(path) as z:
        if z.testzip() or len(set(z.namelist()))!=len(z.namelist()):
            raise ValueError("Invalid target archive")
        members = set()
        for member in sorted(z.namelist()):
            if not member.endswith("/certificate.json"):
                continue
            payload = z.read(member)
            packet = json.loads(payload)
            w = tuple(packet["weight"])
            tag = "-".join(map(str,w))
            receipt = json.loads(z.read(tag+"/review.json"))
            if (w in weights or member!=tag+"/certificate.json" or packet["colours"]!=n
                    or packet["theorem_sha256"]!=THEOREM_SHA256 or packet["prime"]!=1000003
                    or (receipt["colours"],tuple(receipt["weight"]),receipt["kernel_upper"])!=(n,w,0)
                    or receipt["certificate_sha256"]!=sha256(payload).hexdigest()
                    or any(s["kernel_upper"]!=0 for s in packet["sectors"])):
                raise ValueError("Invalid native weight or determinant review")
            members.update((member,tag+"/review.json"))
            if replay:
                independently = review(repository,data,packet,colour_method)
                independently["certificate_sha256"] = sha256(payload).hexdigest()
                if json.loads(json.dumps(independently))!=receipt:
                    raise ArithmeticError("Independent native determinant replay differs")
            weights.add(w)
        if members!=set(z.namelist()) or not weights:
            raise ValueError("Unexpected or missing target archive member")
    return weights


def calculate(repository, data, n, replay=False, extension=None):
    theorem = repository/"algorithms/perturbative_cartan_targets.md"
    if sha256(theorem.read_bytes()).hexdigest()!=THEOREM_SHA256:
        raise ValueError("The pagewise Cartan theorem differs")
    lower, level, level_review, axes, axes_review, counts, targets = [
        data/k for k in (f"su{n}-schur8-cartan.json",f"su{n}-level18.zip",f"su{n}-level18-review.json",
                         "one-direction-census.json","one-direction-review.json",f"su{n}-cochains.csv.gz",
                         f"su{n}-cartan-targets.zip")]
    pins = {p.name:sha256(p.read_bytes()).hexdigest() for p in (lower,level,level_review,axes,axes_review,counts,targets)}
    source = contents(lower)
    previous = contents(level_review)
    if (source["colours"]!=n or source["taylor_degree_through"]!=8 or source["theorem_sha256"]!=THEOREM_SHA256
            or any(source["input_sha256"][p.name]!=pins[p.name] for p in (axes,axes_review,level,level_review))
            or previous["colours"]!=n or previous["cartan_rank"]!=previous["cohomology"]
            or previous["archive_sha256"]!=pins[level.name]):
        raise ValueError("Earlier Cartan certificates refer to different inputs")
    current, = (r for r in contents(axes) if r["colours"]==n)
    checked, = (r for r in contents(axes_review) if r["colours"]==n)
    known = tested_axes(current,checked)
    with ZipFile(level) as z:
        known.update(tuple(w) for r in json.loads(z.read("level.json"))["representatives"] for w in r["orbit"])
    original = archive_weights(repository,data,targets,n,replay,
                               "coefficients" if extension is not None else "antisymmetrizer")
    known.update(original)
    if extension is not None:
        additional = archive_weights(repository,data,extension,n,replay,"coefficients")
        if additional & original or any(sum(w) != 10 for w in additional):
            raise ValueError("The extension requires distinct, new degree-ten charges")
        pins[extension.name] = sha256(extension.read_bytes()).hexdigest()
        known.update(additional)
    bmn_file = data / f"su{n}-bmn-sources.json"
    span_file = data / f"su{n}-level20-span.zip"
    bmn = contents(bmn_file)
    for path in (bmn_file,span_file):
        pins[path.name] = sha256(path.read_bytes()).hexdigest()
    comparison = bmn["degree10_cartan"]
    pure = {tuple(w):h for w,h in comparison["injective"]}
    if (bmn["upstream_git_blob"] != SOURCE_BLOBS[n] or bmn["colours"] != n
            or bmn["native_character_sha256"] != pins[counts.name]
            or comparison["archive_sha256"] != pins[span_file.name]
            or set(pure) != {(i,j,10-i-j) for i in range(11) for j in range(11-i)}
            or len(pure) != len(comparison["injective"])
            or min(pure.values()) < 0 or sum(pure.values()) != bmn["by_level"]["20"]["classical"]):
        raise ValueError("The derivative-free level-20 Cartan determinants or upper bounds differ")
    known.update((0,0,*w) for w in pure)
    detected = {}
    diagrams = {}
    injectable = set()
    for q in (9,10):
        shapes, table = coefficients(q,repository)
        candidates = sorted(w for w in known if sum(w)==q)
        seen = {}
        for i,shape in enumerate(shapes):
            for w in candidates:
                if table[w][i]:
                    seen[shape] = dict(diagram=shape,weight=w,multiplicity=table[w][i])
                    break
        detected[q] = list(seen.values())
        diagrams[q] = len(shapes)
        for w,mults in table.items():
            strips = branching(w)
            if [strips.get(s,0) for s in shapes]!=mults:
                raise ArithmeticError("Signed characters and strip addition disagree")
            if set(strips)<=set(seen):
                injectable.add(w)
    def restricts_injectively(w):
        return sum(w)<=8 or w in injectable

    charge_rows = defaultdict(dict)
    with gzip.open(counts,"rt") as stream:
        next(stream)
        for line in stream:
            group,j,a,b,i,k,l,y,p,stable,finite,identities = map(int,line.split(","))
            w = (a,b,i,k,l)
            if group!=n or j!=2*sum(w)+a+b or stable-finite!=identities or (y,p) in charge_rows[w]:
                raise ValueError("Invalid cochain character")
            charge_rows[w][y,p] = finite
    levels = defaultdict(Counter)
    degrees = defaultdict(Counter)
    arrows = defaultdict(Counter)
    eligible = defaultdict(Counter)
    remaining = defaultdict(Counter)
    fourth = []
    for w,rows in charge_rows.items():
        q = sum(w)
        j = 2*q+sum(w[:2])
        levels[j]["ordinary_charges"] += 1
        all_targets_injective = True
        for r in range(1,min(w[2:])+1):
            target = w[0]+r,w[1]+r,*(x-r for x in w[2:])
            if 2*sum(target)+sum(target[:2])!=j or target not in charge_rows:
                raise ArithmeticError("A charge shift leaves its physical level")
            target_injective = restricts_injectively(target)
            eligible[j][r] += 1
            arrows[j][r] += int(not target_injective)
            all_targets_injective = all_targets_injective and target_injective
            # The full derivative-free source certificate gives closed
            # completions for all of its classes, including the SU(3) threshold.
            source_closed = w[:2] == (0,0)
            if source_closed and bmn["by_level"][str(j)]["classical"] != (
                    bmn["by_level"][str(j)]["gravitons"] + bmn["by_level"][str(j)]["threshold"]):
                raise ArithmeticError("The derivative-free source is incomplete")
            remaining[j][r] += int(not (source_closed or target_injective))
            if r == 4:
                fourth.append(dict(level=j, source=w, target=target,
                                   closed_derivative_free_source=source_closed,
                                   injective_cartan_target=target_injective))
        if not restricts_injectively(w):
            continue
        if set(rows)!={(y,p) for y in range(q+1) for p in (-1,1)}:
            raise ValueError("Missing finite length or conjugation parity")
        values = [sum(p*(-1)**y*f for (y,c),f in rows.items() if c==p) for p in (-1,1)]
        if min(values)<0:
            raise ArithmeticError("Cartan support contradicts the parity-refined Euler characteristic")
        for row in (levels[j],degrees[q]):
            row.update(certified_charges=1,cohomology=sum(values),odd=values[0],even=values[1],
                       registered_blocks=len(rows),permanent=sum(values) if all_targets_injective else 0,
                       permanent_charges=int(all_targets_injective))
    expected = {row[2:7] for row in blocks(n,CUTOFFS[n])}
    if expected!=set(charge_rows):
        raise ArithmeticError("Ordinary charge inventory is incomplete")
    if sum(degrees[q]["permanent"] for q in range(9))!=source["permanent"]:
        raise ArithmeticError("Parity-refined Euler counts disagree with the earlier native cohomology")
    return dict(colours=n, input_sha256=pins, theorem_sha256=THEOREM_SHA256, diagrams=diagrams,
                detected=detected, by_degree=dict(sorted(degrees.items())), by_level=dict(sorted(levels.items())),
                eligible_charge_arrows=dict(sorted(eligible.items())), unexcluded_charge_arrows=dict(sorted(arrows.items())),
                after_derivative_free_sources=dict(sorted(remaining.items())),
                fourth_order_sources=sorted(fourth,key=lambda row:(row["level"],row["source"])))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--replay",action="store_true",help="Reconstruct every native determinant as well")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.repository.resolve(),a.data,a.colours,a.replay)
    encoded=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(encoded)
    elif a.verify.read_bytes()!=encoded:
        raise ArithmeticError("Taylor-support and order certificate differs")
    print(a.colours,result["by_degree"][9],flush=True)
