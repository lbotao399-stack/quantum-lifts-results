"""Apply odd Taylor translations to the published three-colour seven-letter primitive."""
import argparse
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import fmpq

from cartan_dressings import Diagonal
from degree_ten_census import digest, read
from low_levels import native
from narrow_taylor_ward import highest_weight
from review_cartan_dressings import CoordinateCheck
from review_low_levels import as_word
from review_orbit_level import THEOREM_SHA256
from review_schur_census import coefficients
from schur_characters import branching, horizontal, partitions


def on_letter(letter, axis, flavour, operation):
    a, b, slots = letter
    sign = (-1)**sum(i > flavour for i in slots)
    if operation in ("translation", "reverse"):
        if flavour in slots or (operation == "reverse" and not letter[axis]):
            return 0, letter
        return sign, (a-int(operation == "reverse" and axis == 0),
                      b-int(operation == "reverse" and axis == 1), tuple(sorted((*slots, flavour))))
    if operation not in ("contraction", "exterior_lowering", "forward"):
        raise ValueError(operation)
    if flavour not in slots:
        return 0, letter
    if operation == "exterior_lowering":
        scale = len(slots)-1
    else:
        scale = a+b if operation == "contraction" else letter[axis]+1
    return sign*scale, (a+int(operation == "forward" and axis == 0),
                        b+int(operation == "forward" and axis == 1), tuple(i for i in slots if i != flavour))


def trace_action(su, expr, axis, flavour, operation):
    result = Counter()
    for traces, coefficient in expr.items():
        phase = 1
        for h, trace in enumerate(traces):
            for i, letter in enumerate(trace):
                c, v = on_letter(letter, axis, flavour, operation)
                if c:
                    changed = trace[:i]+(v,)+trace[i+1:]
                    result[traces[:h]+(changed,)+traces[h+1:]] += phase*c*coefficient
                if len(letter[2]) % 2 == 0:
                    phase = -phase
    return su.canonical(result)


def check_native(su):
    from fortuity.full.letters import letters_up_to
    tests = Counter()
    for l in letters_up_to(3, 3):
        if sum(l[:2]) + len(l[2]) > 6:
            continue
        cycle = su.canonical({((l, (0,0,(0,)), (0,0,(1,))),): 1})
        differential = su.differential(cycle)
        conjugate = su.conjugate(cycle)
        for i in range(3):
            for operation, axes in (("translation", (0,)), ("contraction", (0,)), ("exterior_lowering", (0,)),
                                    ("reverse", (0,1)), ("forward", (0,1))):
                for axis in axes:
                    value = trace_action(su, cycle, axis, i, operation)
                    check = Counter(su.differential(value))
                    check.update(trace_action(su, differential, axis, i, operation))
                    if any(check.values()) or su.conjugate(value) != trace_action(su, conjugate, axis, i, operation):
                        raise ArithmeticError(("Odd action fails on an invariant trace", l, i, operation))
                    tests["invariant_differential_and_conjugation"] += 1
            for j in range(3):
                bracket = Counter()
                for f, first, g, second in ((i,"translation",j,"contraction"), (j,"contraction",i,"translation")):
                    c, v = on_letter(l, 0, f, first)
                    d, other = on_letter(v, 0, g, second)
                    bracket[other] += c*d
                if bracket != Counter({l: sum(l[:2]) if i == j else 0}):
                    raise ArithmeticError(("The odd anticommutator differs", l, i, j))
                tests["letter_anticommutators"] += 1
                bracket = Counter()
                for f, first, g, second in ((j,"translation",i,"exterior_lowering"),
                                             (i,"exterior_lowering",j,"translation")):
                    c, v = on_letter(l, 0, f, first)
                    d, target = on_letter(v, 0, g, second)
                    bracket[target] += c*d
                a, b, slots = l
                expected = Counter({l: len(slots) if i == j else 0})
                if i in slots:
                    # Remove i with the right exterior derivative and then insert j.
                    h = slots.index(i)
                    remaining = slots[:h]+slots[h+1:]
                    c, target = on_letter((a,b,remaining), 0, j, "translation")
                    expected[target] -= (-1)**(len(slots)-h-1)*c
                if bracket != expected:
                    raise ArithmeticError(("The exterior Euler and flavour terms differ", l, i, j))
                tests["exterior_anticommutators"] += 1
            for axis in range(2):
                raised = list(l)
                raised[axis] += 1
                c, left = on_letter(tuple(raised), 0, i, "exterior_lowering")
                d, right = on_letter(l, 0, i, "exterior_lowering")
                right = list(right)
                right[axis] += 1
                if c != d or c and (left != tuple(right) or raised[axis] != right[axis]):
                    raise ArithmeticError(("Exterior lowering and dotted translation differ", l, i, axis))
                tests["exterior_dotted_commutators"] += 1
    return dict(tests)


def diagonal_action(poly, chart, indices, axis, flavour, operation):
    changes, result = {}, Counter()
    for word, coefficient in poly.items():
        phase = 1
        for i, k in enumerate(word):
            if k not in changes:
                letter, colour = chart.variables[k]
                c, v = on_letter(letter, axis, flavour, operation)
                changes[k] = (c, indices[v,colour]) if c else (0, k)
            c, j = changes[k]
            if c:
                rest = word[:i]+word[i+1:]
                pos = bisect_left(rest, j)
                if j not in chart.odd or pos == len(rest) or rest[pos] != j:
                    swaps = sum(t in chart.odd for t in rest[min(i,pos):max(i,pos)]) if j in chart.odd else 0
                    result[rest[:pos]+(j,)+rest[pos:]] += coefficient*c*phase*(-1)**swaps
            if k in chart.odd:
                phase = -phase
    return {w:c for w,c in result.items() if c}


def polynomial_record(poly, chart):
    first = min(poly)
    checksum = sha256()
    for w, c in sorted(poly.items()):
        checksum.update((json.dumps([w, str(c)], separators=(",",":"))+"\n").encode())
    return dict(terms=len(poly), sha256=checksum.hexdigest(), monomial=[chart.variables[k] for k in first],
                coefficient=str(poly[first]))


def calculate(repository, data):
    names = ("su3-pure-dotted-primitive.json", "su3-pure-dotted-primitive-review.json",
             "su3-dressing-characters.json", "su3-dressing-characters-review.json",
             "su3-degree11-complete.json", "su3-degree11-all-rotations.json",
             "su3-level25-complete.json", "su-translation-ward.json", "su3-level26-translations.json",
             "reverse-ward-nine.json", "reverse-ward-nine-native.json",
             "su3-pure-six-six-through-seven-review.json")
    (seed, review, dressing, dressing_review, eleven, rotations, level25, ward, single,
     reverse, native_ward, target_review) = [read(data/k) for k in names]
    pins = {k:digest(data/k) for k in names}
    target_archive = "su3-pure-six-six-through-seven.zip"
    pins[target_archive] = digest(data/target_archive)
    if (digest(repository/"algorithms/perturbative_cartan_targets.md") != THEOREM_SHA256
            or eleven["cartan_theorem_sha256"] != THEOREM_SHA256
            or eleven["input_sha256"]["su3-degree11-all-rotations.json"] != pins[names[5]]
            or ward["input_sha256"]["su3-level26-translations.json"] != pins[names[8]]
            or reverse["degree"] != native_ward["degree"] or native_ward["degree"] < 13-(7-2)
            or native_ward["input_colours"] != list(range(8))
            or native_ward["coefficient_sha256"] != sha256(json.dumps(
                reverse["coefficients"], separators=(",",":")).encode()).hexdigest()):
        raise ValueError("The pagewise Cartan or reverse Taylor Ward hypotheses differ")
    if (target_review["archive_sha256"] != pins[target_archive] or target_review["colours"] != 3
            or (target_review["minor_prime"], target_review["check_prime"]) != (1000003,1000033)
            or target_review["through_length"] != 7 or len(target_review["weights"]) != 1
            or target_review["weights"][0]["weight"] != [6,6,0,0,0]):
        raise ValueError("The first-order target review has a different scope")
    target = target_review["weights"][0]["lengths"][-1]
    if target["length"] != 7 or target["cochains"] != target["incoming"]+target["outgoing"]:
        raise ArithmeticError("The length-seven (6,6) first-order target has cohomology")
    shift = (1,1,-1,-1,-1)
    shifted = tuple(v+s for v,s in zip(highest_weight((5,5,3)),shift,strict=True))
    partners = [s for s in partitions(12) if (len(s)<3 or s[2]<=3) and highest_weight(s)==shifted]
    if partners != [(6,6)]:
        raise ArithmeticError("There is a different first-order Taylor partner")
    if (review["certificate_sha256"] != pins[names[0]] or review["stable_cohomology"] or seed["diagram"] != [5,5]
            or (seed["length"], seed["parity"], seed["weight"]) != (7,-1,[5,5,0,0,0])
            or dressing_review["packet_sha256"] != pins[names[2]] or rotations["injective_diagrams"] != eleven["diagrams"]
            or not level25["all_minors"] or level25["three_dot"]["dimension"] != level25["three_dot"]["products"]):
        raise ValueError("The primitive, parent products or lower-degree Cartan theorem differs")
    nine, ten = dressing["degrees"]
    if (nine["degree"] != 9 or any("7" in r["lengths"] for r in nine["outside_products"])
            or [(r["diagram"], r["lengths"]["7"]) for r in ten["outside_products"] if "7" in r["lengths"]]
               != [([5,5],1)]):
        raise ArithmeticError("Unexpected length-seven indecomposable multiplicities")
    su = native(repository)
    tests = check_native(su)
    trace = {as_word(w):fmpq(c) for w,c in seed["trace"]}
    envelope = Diagonal(3,(5,5,3,3,3))
    chart = CoordinateCheck(None,3,tuple(seed["weight"]),envelope.basis)
    indices = {v:i for i,v in enumerate(chart.variables)}
    pure = chart.polynomial(trace.items())
    if pure != {chart.monomial(k,envelope.width,7):c for k,c in envelope.expression(trace).items()}:
        raise ArithmeticError("The two pure trace polynomial evaluations differ")
    def act(poly, axis, f, operation):
        return diagonal_action(poly, chart, indices, axis, f, operation)

    pairings = [(d,f) for f in range(3) for d in (0,1)]
    bottom, stages = pure, []
    for d,f in pairings:
        bottom = act(bottom, d, f, "reverse")
        stages.append(len(bottom))
    lifted = bottom
    for d,f in reversed(pairings):
        lifted = act(lifted, d, f, "forward")
    scale = lifted[min(pure)] / pure[min(pure)]
    if not scale or lifted != {w:scale*c for w,c in pure.items()}:
        raise ArithmeticError("The six inverse Taylor shears do not recover the primitive")
    translated = {tuple(r["weight"]):r["by_length"] for r in single["charges"]}
    intersections = {tuple(r["weight"]):r["intersection_by_length"] for r in ward["su3_level26"]}
    if any(translated[w] != intersections[w] for w in translated if sum(w) == 11):
        raise ArithmeticError("A four-dot degree-eleven translation could be indecomposable")
    balanced_weights = [w for w in coefficients(10, repository)[1]
                        if sum(w[:2]) == 4 and branching(w).get((5,5),0)]
    if balanced_weights != [(2,2,2,2,2)] or branching(balanced_weights[0])[(5,5)] != 1:
        raise ArithmeticError("The balanced component is not a single flavour determinant")
    checks, descendants, diagrams = [], [], []
    for count in (1,2,3):
        shape = (5,5,count)
        shapes, table = coefficients(10+count, repository)
        allowed = [s for s in partitions(10+count) if horizontal((5,5),s)]
        levels = Counter()
        for w, row in table.items():
            m = branching(w)
            if any(row[shapes.index(s)] != m.get(s,0) for s in allowed):
                raise ArithmeticError("The signed and strip characters differ on a Pieri summand")
            if sum(w[:2]) == 4 and any(m.get(s,0) for s in allowed if s != shape):
                raise ArithmeticError("Another horizontal-strip summand reaches four dots")
            levels[2*sum(w)+sum(w[:2])] += m.get(shape,0)
        minimum_weights = {}
        for subset in combinations(range(3),count):
            value = bottom
            for i in subset:
                value = act(value, 0, i, "translation")
            descendants.append(dict(flavours=subset, **polynomial_record(value,chart)))
            w = (2, 2, *(2+int(i in subset) for i in range(3)))
            minimum_weights[w] = 1
            if count == 1:
                for j in range(3):
                    bracket = Counter(act(value,0,j,"contraction"))
                    bracket.update(act(act(bottom,0,j,"contraction"),0,subset[0],"translation"))
                    expected = {w:4*c for w,c in bottom.items()} if subset[0] == j else {}
                    if bracket != Counter(expected):
                        raise ArithmeticError("The signed diagonal anticommutator differs on the balanced class")
                    checks.append([subset[0],j,len(expected)])
        if minimum_weights != {w:row[shapes.index(shape)] for w,row in table.items()
                               if sum(w[:2])==4 and row[shapes.index(shape)]}:
            raise ArithmeticError("The translated vectors do not span the minimum-level component")
        diagrams.append(dict(diagram=shape, minimum_level=24+2*count,
                             dimension=sum(levels.values()), through_30=sum(v for j,v in levels.items() if j<=30),
                             by_level={j:v for j,v in sorted(levels.items()) if v}))
    return dict(colours=3, length=7, input_sha256=pins, native_checks=tests,
                cartan_theorem_sha256=THEOREM_SHA256, first_order_target=target,
                pure=polynomial_record(pure,chart), reverse_shear_terms=stages,
                balanced=polynomial_record(bottom,chart), inverse_shear_coefficient=str(scale),
                balanced_anticommutators=checks, descendants=descendants, diagrams=diagrams)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(), a.data)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The odd translation receipt differs")
    print(result["inverse_shear_coefficient"], [(r["diagram"],r["dimension"]) for r in result["diagrams"]])
