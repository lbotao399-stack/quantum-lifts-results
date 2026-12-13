"""Independently verify the complete two-copy scalar pilot and a native minor.

Only the native Lie data, saved scalar candidates and saved marked factors
are shared with the C++ producer. Exterior signs, lowest lines, all actions,
and the relevant coupled calculation are rebuilt with Python tuples.
"""
import argparse
import base64
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import resource
from time import monotonic_ns, process_time_ns

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FIRST_LABELS = ((0,0,0,0), (0,0,0,2), (0,1,0,0), (2,0,0,0), (0,0,2,0))
LOWER_LABELS = ((1,0,0,0), (0,1,0,0))
INPUT_LABEL = (0,0,0,8)
OUTPUT_LABEL = (1,0,0,6)


def digest(data):
    return sha256(data).hexdigest()


def wedge(word):
    if len(set(word)) != len(word):
        return (), 0
    sign = (-1) ** sum(word[i] > word[j] for i in range(len(word))
                      for j in range(i + 1, len(word)))
    return tuple(sorted(word)), sign


def mask_word(mask):
    return tuple(i for i in range(52) if mask & (1 << i))


def add(target, key, row, coefficient):
    if not coefficient:
        return
    if key not in target:
        target[key] = [coefficient * value for value in row]
    else:
        for i, value in enumerate(row):
            target[key][i] += coefficient * value


def clean(values):
    return {key: row for key, row in values.items() if any(row)}


def nullspace(rows, columns):
    if not columns:
        return []
    if not rows:
        return [[Fraction(i == j) for j in range(columns)] for i in range(columns)]
    matrix = fmpq_mat([[str(value) for value in row] for row in rows])
    reduced, rank = matrix.rref()
    pivots = []
    for i in range(rank):
        pivots.append(next(j for j in range(columns) if reduced[i,j]))
    free = [j for j in range(columns) if j not in pivots]
    output = [[Fraction(0) for _ in free] for _ in range(columns)]
    for column, j in enumerate(free):
        output[j][column] = Fraction(1)
        for i, pivot in enumerate(pivots):
            output[pivot][column] = -Fraction(str(reduced[i,j]))
    return output


def determinant2(rows):
    return rows[0][0]*rows[1][1] - rows[0][1]*rows[1][0]


def first_minor(polynomial):
    selected = []
    for key, row in sorted(polynomial.items()):
        if not selected:
            if any(row):
                selected.append((key, row))
        elif determinant2([selected[0][1], row]):
            selected.append((key, row))
            return selected, determinant2([value for _,value in selected])
    raise AssertionError("No independent two-column coordinate minor")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--archive", type=Path, default=HERE / "data/scalar-pilot-0008.json.gz")
    parser.add_argument("--output", type=Path, default=HERE / "scalar-pilot-review.json")
    args = parser.parse_args()
    started, cpu_started = monotonic_ns(), process_time_ns()
    if args.work:
        files = {path.name:path.read_text() for path in args.work.glob("pilot-*.txt")}
    else:
        files = json.loads(gzip.decompress(args.archive.read_bytes()))
    raw = base64.b64decode((ROOT / "algorithms/f4_seventh_extension_20261212/native.b64").read_bytes())
    assert digest(raw) == "2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b"
    native = json.loads(gzip.decompress(raw))
    brackets = [[{} for _ in range(52)] for _ in range(52)]
    for i,j,values in native["brackets"]:
        brackets[i][j] = dict(values)
        brackets[j][i] = {k:-value for k,value in values}
    metric = {(i,j):int(value) for i,j,value in native["metric"]}
    inverse = {(i,j):Fraction(value) for i,j,value in native["inverse"]}
    weights = [tuple(brackets[h][i].get(i,0) for h in range(4)) for i in range(52)]
    positive = [i for i in range(4,52) if weights[i] > (0,0,0,0)]
    by_weight = {value:i for i,value in enumerate(weights) if i>=4}
    opposite = {i:by_weight[tuple(-value for value in weights[i])] for i in range(4,52)}
    rho2 = tuple(sum(weights[i][j] for i in positive) for j in range(4))
    coroots = []
    for raising,lowering in zip(native["raising"],native["lowering"]):
        h = brackets[raising][lowering]
        denominator = sum(value * weights[raising][j] for j,value in h.items())
        coroots.append([Fraction(2*h.get(j,0),denominator) for j in range(4)])
    inverse_coroots = fmpq_mat([[str(value) for value in row] for row in coroots]).inv()
    theta = [(j,-int(sign)) for j,sign in native["longest_weyl"]]

    @cache
    def word_weight(word):
        return tuple(sum(weights[i][j] for i in word) for j in range(4))

    @cache
    def labels(word):
        value = word_weight(word)
        result = tuple(sum(x*y for x,y in zip(value,root)) for root in coroots)
        assert all(value.denominator==1 for value in result)
        return tuple(map(int,result))

    @cache
    def raw_from_labels(value):
        return tuple(sum(Fraction(str(inverse_coroots[i,j]))*value[j] for j in range(4)) for i in range(4))

    @cache
    def casimir(value):
        raw_value = raw_from_labels(value)
        output = sum(x*(raw_value[j]+rho2[j])*inverse.get((i,j),0)
                     for i,x in enumerate(raw_value) for j in range(4))
        assert output.denominator==1
        return int(output)

    @cache
    def exterior_action(root,word):
        out = Counter()
        for slot,a in enumerate(word):
            for b,value in brackets[root][a].items():
                changed,sign = wedge(word[:slot]+(b,)+word[slot+1:])
                if sign:
                    out[changed] += sign*value
        return tuple((word,value) for word,value in out.items() if value)

    def act_word(root,polynomial):
        out = {}
        for word,row in polynomial.items():
            for changed,value in exterior_action(root,word):
                add(out,changed,row,value)
        return clean(out)

    def act_pair(root,polynomial):
        out = {}
        for (first,second),row in polynomial.items():
            for changed,value in exterior_action(root,first):
                add(out,(changed,second),row,value)
            for changed,value in exterior_action(root,second):
                add(out,(first,changed),row,value)
        return clean(out)

    @cache
    def exterior_metric(left,right):
        if not left:
            return int(not right)
        return sum((-1)**j * metric.get((left[0],b),0)
                   * exterior_metric(left[1:],right[:j]+right[j+1:])
                   for j,b in enumerate(right))

    exterior_words = {degree:defaultdict(list) for degree in (2,3)}
    for degree,groups in exterior_words.items():
        for word in combinations(range(52),degree):
            groups[labels(word)].append(word)

    def lowest_line(degree,highest):
        words = exterior_words[degree][tuple(-value for value in highest)]
        rows = {}
        for column,word in enumerate(words):
            for simple,lowering in enumerate(native["lowering"]):
                for changed,value in exterior_action(lowering,word):
                    rows.setdefault((simple,changed),[0]*len(words))[column] += value
        kernel = nullspace(list(rows.values()),len(words))
        assert kernel and len(kernel[0])==1
        denominator = lcm(*(row[0].denominator for row in kernel))
        low = {word:int(denominator*row[0]) for word,row in zip(words,kernel) if row[0]}
        high = {}
        for word,value in low.items():
            changed,sign = wedge(tuple(theta[a][0] for a in word))
            for a in word:
                sign *= theta[a][1]
            high[changed] = value*sign
        norm = sum(x*y*exterior_metric(a,b) for a,x in low.items() for b,y in high.items())
        assert norm>0
        return low,high,norm

    triples = [lowest_line(3,highest) for highest in FIRST_LABELS]
    pairs = [lowest_line(2,highest) for highest in LOWER_LABELS]
    print("independent native exterior extremals",flush=True)

    scalar = [{} for _ in range(5)]
    lines = iter(files["pilot-scalar.txt"].splitlines())
    assert int(next(lines))==2
    for line in lines:
        fields = line.split();assert len(fields)==5
        branch,a,b = map(int,fields[:3])
        word = mask_word(a),mask_word(b)
        assert 0<=branch<5 and len(word[0])==len(word[1])==3 and word not in scalar[branch]
        row = [Fraction(value) for value in fields[3:]]
        assert any(row)
        scalar[branch][word] = row
        assert labels(word[0]+word[1]) == tuple(x-y for x,y in zip(INPUT_LABEL,FIRST_LABELS[branch]))

    all_scalar = {(branch,word):row for branch,part in enumerate(scalar) for word,row in part.items()}
    scalar_minor,scalar_determinant = first_minor(all_scalar)
    for branch,part in enumerate(scalar):
        for root,power in zip(native["raising"],FIRST_LABELS[branch]):
            value = part
            for _ in range(power+1):
                value = act_pair(root,value)
            assert not value,(branch,"highest")
        transfer = {}
        for (first,second),row in part.items():
            for i,a in enumerate(first):
                changed,sign = wedge((a,)+second)
                if sign:
                    add(transfer,(first[:i]+first[i+1:],changed),row,(-1)**i*sign)
        assert not clean(transfer),(branch,"second-third transfer")

    # Complete first-second transfer: both exterior-square lowest lines,
    # every first exterior-cube branch, and all spectator coordinates.
    transfer = {}
    for branch,part in enumerate(scalar):
        if not part:
            continue
        low,high,norm = triples[branch]
        for lower,(low2,high2,norm2) in enumerate(pairs):
            @cache
            def first_contraction(a):
                source = tuple(x-y for x,y in zip(LOWER_LABELS[lower],labels((a,))))
                denominator = casimir(FIRST_LABELS[branch])-casimir(source)
                if denominator<0:
                    return {}
                if denominator==0:
                    if source!=FIRST_LABELS[branch]:
                        return {}
                    coefficient = 0
                    for word,value in low2.items():
                        changed,sign = wedge((a,)+word)
                        if sign:
                            coefficient += sum(value*sign*x*exterior_metric(changed,high_word)
                                               for high_word,x in high.items())
                    coefficient = Fraction(coefficient,norm)
                    return {word:[coefficient*x for x in row] for word,row in part.items()} if coefficient else {}
                output = {}
                for raising in positive:
                    lowering = opposite[raising]
                    for b,value in brackets[lowering][a].items():
                        coefficient = 2*inverse[raising,lowering]*value/denominator
                        for word,row in act_pair(raising,first_contraction(b)).items():
                            add(output,word,row,coefficient)
                return clean(output)
            for a in range(52):
                for (first,second),row in first_contraction(a).items():
                    for b in range(52):
                        coefficient = inverse.get((a,b),0)
                        if not coefficient:
                            continue
                        changed,sign = wedge((b,)+first)
                        if sign:
                            add(transfer,(lower,changed,second),row,coefficient*sign)
    transfer_rows = len(transfer)
    assert not clean(transfer)
    character = json.loads((ROOT / "algorithms/physical_to80_20261213/f4_schur333.json").read_text())
    assert next(row["multiplicity"] for row in character["decomposition"]
                if tuple(row["highest_weight"])==INPUT_LABEL)==2
    print("complete two-copy scalar basis and both adjacent transfers",flush=True)

    @cache
    def adjoint_seeds(highest,output):
        difference = tuple(x-y for x,y in zip(output,highest))
        colours = [i for i in range(52) if labels((i,))==difference]
        if not colours:
            return (),()
        rows = {}
        for column,colour in enumerate(colours):
            for simple,root in enumerate(native["raising"]):
                value = {(colour,):[1]}
                for _ in range(highest[simple]+1):
                    value = act_word(root,value)
                for (changed,),coefficient in value.items():
                    rows.setdefault((simple,changed),[0]*len(colours))[column] += coefficient[0]
        kernel = nullspace(list(rows.values()),len(colours))
        return tuple(colours),tuple(tuple(row) for row in kernel)

    colours,kernel = adjoint_seeds(INPUT_LABEL,OUTPUT_LABEL)
    assert len(colours)==1 and kernel==((Fraction(1),),)
    top_colour = colours[0]
    selected_marked = {}
    for branch,part in enumerate(scalar):
        if not part:
            continue
        @cache
        def coupled(i):
            if i==top_colour:
                return part
            denominator = casimir(INPUT_LABEL)-casimir(tuple(x-y for x,y in zip(OUTPUT_LABEL,labels((i,)))))
            if denominator<=0:
                return {}
            output = {}
            for raising in positive:
                lowering = opposite[raising]
                for previous in range(52):
                    coefficient = brackets[raising][previous].get(i,0)
                    if coefficient:
                        scale = -2*inverse[raising,lowering]*coefficient/denominator
                        for word,row in act_pair(lowering,coupled(previous)).items():
                            add(output,word,row,scale)
            return clean(output)
        for i in range(52):
            for (first,second),row in coupled(i).items():
                for position,a in enumerate(second):
                    for marked,value in brackets[i][a].items():
                        add(selected_marked,(branch,marked,first,second[:position]+second[position+1:]),
                            row,(-1)**position*value)
        print("literal marked scalar branch",branch,flush=True)
    selected_marked = clean(selected_marked)
    saved_marked = {}
    lines = iter(files["pilot-marked-1006.txt"].splitlines())
    columns,couplings,count = map(int,next(lines).split())
    assert columns==2 and couplings==1
    for line in lines:
        fields = line.split();assert len(fields)==6
        branch,marked,a,b = map(int,fields[:4])
        key = branch,marked,mask_word(a),mask_word(b)
        assert key not in saved_marked
        saved_marked[key] = [Fraction(value) for value in fields[4:]]
    assert count==len(saved_marked)==60235 and selected_marked==saved_marked
    print("all 60235 native marked scalar rows agree",flush=True)

    # Read the complete marked ghost type, recovering every original f_a.
    ghost = {}
    with gzip.open(HERE / "data/marked-ghosts.txt.gz","rt") as stream:
        types = int(stream.readline())
        for _ in range(types):
            header = list(map(int,stream.readline().split()))
            rows = [stream.readline() for _ in range(header[6])]
            if tuple(header[:4])==INPUT_LABEL:
                assert header[4:6]==[1,2]
                for line in rows:
                    mark,mask,numerator = map(int,line.split())
                    ghost[mark,mask_word(mask)] = [Fraction(numerator,header[7])]
    assert len(ghost)==4
    contractions = [{} for _ in range(52)]
    for (mark,word),row in ghost.items():
        for a in range(52):
            add(contractions[a],word,row,metric.get((a,mark),0))
    contractions = [clean(value) for value in contractions]
    top_ghost = contractions[top_colour]
    assert len(top_ghost)==1
    for root,power in zip(native["raising"],(1,1,3,1)):
        value = top_ghost
        for _ in range(power):
            value = act_word(root,value)
        assert not value,"complete A3 highest presentation on output"

    # Reconstruct the whole ghost mark from the one output highest vector.
    # Equality in every colour proves that no other coupled output survives.
    def height(value):
        return casimir(value)-casimir(tuple(-x for x in value))
    top_height = height(OUTPUT_LABEL)
    @cache
    def ghost_lower(a):
        if a==top_colour:
            return top_ghost
        weight = tuple(x+y for x,y in zip(INPUT_LABEL,labels((a,))))
        if height(weight)>=top_height:
            return {}
        denominator = casimir(OUTPUT_LABEL)-casimir(weight)
        if denominator<=0:
            return {}
        output = {}
        for raising in positive:
            lowering = opposite[raising]
            for previous,value in brackets[raising][a].items():
                coefficient = 2*inverse[raising,lowering]*value/denominator
                for word,row in act_word(lowering,ghost_lower(previous)).items():
                    add(output,word,row,coefficient)
        return clean(output)
    for a in range(52):
        assert ghost_lower(a)==contractions[a],("complete ghost reconstruction",a)
    reflected,sign = theta[top_colour]
    top_norm = sign*metric[top_colour,reflected]
    assert top_norm>0
    ghost_word,ghost_row = next(iter(top_ghost.items()))
    ghost_coefficient = ghost_row[0]/top_norm
    full_rows = {key:[ghost_coefficient*value for value in row] for key,row in selected_marked.items()}
    minor,determinant = first_minor(full_rows)
    assert determinant
    print("native pilot marked rank two",determinant,flush=True)

    # Complete routing into the same output block, preserving every possible
    # input type instead of assuming the pilot columns cannot cancel globally.
    previous = json.loads((HERE / "review-receipt.json").read_text())["records"]
    routing,raw_counts = [],[]
    char3 = {weight:len(words) for weight,words in exterior_words[3].items()}
    for row in previous:
        if not row["ghost_columns"]:
            continue
        highest = tuple(row["weight"])
        colours,kernel = adjoint_seeds(highest,OUTPUT_LABEL)
        copies = len(kernel[0]) if kernel else 0
        if copies:
            routing.append({"input_weight":list(highest),"scalar_copies":row["scalar_copies"],
                            "ghost_columns":row["ghost_columns"],"adjoint_coupling_multiplicity":copies,
                            "possible_input_variables":row["scalar_copies"]*row["ghost_columns"]})
        sizes = []
        for branch in FIRST_LABELS:
            target = tuple(x-y for x,y in zip(highest,branch))
            sizes.append(sum(multiplicity*char3.get(tuple(x-y for x,y in zip(target,weight)),0)
                             for weight,multiplicity in char3.items()))
        raw_counts.append({"input_weight":list(highest),"first_branch_raw_seeds":sizes,"total":sum(sizes)})
    assert len(routing)==10 and sum(row["possible_input_variables"] for row in routing)==1117
    assert len(raw_counts)==97 and sum(row["total"] for row in raw_counts)==61950188
    largest = max(raw_counts,key=lambda row:row["total"])
    assert largest["input_weight"]==[1,0,1,0] and largest["total"]==4170672
    receipt = {
        "passed":True,"input_weight":list(INPUT_LABEL),"output_weight":list(OUTPUT_LABEL),
        "complete_scalar_multiplicity":2,"ghost_multiplicity":1,
        "scalar_coordinate_rows":len(all_scalar),"left_transfer_rows_checked":transfer_rows,
        "native_marked_rows_compared":len(selected_marked),
        "complete_ghost_factor_recovered_colours":52,
        "ghost_highest_colour":top_colour,"ghost_highest_word":list(ghost_word),
        "ghost_highest_coefficient":str(ghost_coefficient),
        "native_two_by_two_minor":[{"row":[key[0],key[1],list(key[2]),list(key[3]),list(ghost_word)],
                                    "coefficients":list(map(str,row))} for key,row in minor],
        "minor_determinant":str(determinant),"complete_pilot_map_rank":2,"complete_pilot_kernel_dimension":0,
        "complete_same_output_routing":routing,"possible_same_output_variables":1117,
        "complete_raw_seed_inventory":raw_counts,
        "source_sha256":digest(Path(__file__).read_bytes()),
        "native_compressed_sha256":digest(raw),
        "candidate_sha256":{name:digest(value.encode()) for name,value in files.items()},
        "elapsed_nanoseconds":monotonic_ns()-started,"cpu_nanoseconds":process_time_ns()-cpu_started,
        "peak_resident_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "scope":"Complete two-variable pilot only. All other types feeding the output remain coupled; the two pilot variables cannot be deleted from the global solve.",
        "old_homogeneous_dual_coordinates_required":2,"compatibility_rows_required":2,"score_credit":0,
    }
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({key:receipt[key] for key in ("passed","complete_pilot_map_rank","minor_determinant",
                                                  "possible_same_output_variables")}),flush=True)


if __name__=="__main__":
    main()
