"""Certify the formal perturbative survival of the native level-30 graviton products."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpq_mat

from flavour_spectrum import flavour_weights
from level_coverage import coverage


def canonical(terms, canon_word):
    result = Counter()
    for (trace,), coefficient in terms.items():
        sign, word = canon_word(trace)
        if sign:
            result[word,] += sign * coefficient
    return {key:c for key,c in result.items() if c}


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]


def decompose(ordinary, descendants):
    words = sorted({w for _,expr in ordinary + descendants for w in expr})
    def coordinates(rows):
        return fmpq_mat([[row.get(w,0) for _,row in rows] for w in words])
    target = coordinates(ordinary)
    source = coordinates(descendants)
    selected = pivots(source)
    if len(selected) != target.rank():
        raise ArithmeticError("The graviton and derivative ranks differ")
    square_rows = pivots(source.transpose())
    square = fmpq_mat([[source[i,j] for j in selected] for i in square_rows])
    coefficients = square.solve(fmpq_mat([[target[i,j] for j in range(target.ncols())] for i in square_rows]))
    all_rows = fmpq_mat([[source[i,j] for j in selected] for i in range(source.nrows())])
    if all_rows * coefficients != target:
        raise ArithmeticError("The coefficients fail away from the selected words")
    return dict(rank=len(selected), trace_count=len(words), determinants=str(square.det()),
                independent_derivatives=[descendants[j][0] for j in selected],
                leading_words=[words[i][0] for i in square_rows],
                components=[name for name,_ in ordinary],
                coefficients=[[i,j,str(v)] for i,row in enumerate(coefficients.tolist())
                              for j,v in enumerate(row) if v])


def factors(repository):
    vendor = repository / "algorithms/bmn_rank_certificates_20261117/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor"
    source_hash = sha256((vendor/"fortuity/bmn/words.py").read_bytes()).hexdigest()
    if source_hash != "f74fba895060d3d5fb88922fff4ff38ff8d03546a8d56e7b25700fa19e93fe3e":
        raise ValueError("The native graviton or cyclic-word conventions differ")
    sys.path.insert(0,str(vendor))
    from fortuity.bmn.words import Q_expr, Qplus_expr, canon_word, expr_sector, graviton_generators
    family = [(label,canonical(row,canon_word)) for label,row in graviton_generators(6,1) if label[1] in (2,4,6)]
    records = []
    for n in (2,4,6):
        descendants = [((label[2], ()),row) for label,row in family if label[:2] == ("u",n)]
        for spin, kind in enumerate(("u","v","w")):
            if spin:
                descendants = [((indices,actions+(m,)),result)
                               for (indices,actions),row in descendants for m in range(3)
                               if (result := canonical(Qplus_expr(row,m),canon_word))]
            named, generated = defaultdict(list), defaultdict(list)
            for items, blocks in (([(k,e) for k,e in family if k[:2] == (kind,n)], named),
                                  (descendants,generated)):
                for label, expr in items:
                    sector = tuple(expr_sector(expr))
                    if sector[0] != spin or any(len(w) != n for (w,) in expr) or canonical(Q_expr(expr),canon_word):
                        raise ArithmeticError("A single trace fails the native charge or closure test")
                    blocks[sector].append((label,expr))
            if named.keys() != generated.keys():
                raise ArithmeticError("The two flavour inventories differ")
            for sector in sorted(named):
                records.append(dict(degree=n, sector=sector, **decompose(named[sector],generated[sector])))
    return source_hash, records


def calculate(repository, data, kernel):
    theorem = sha256(kernel.read_bytes()).hexdigest()
    if theorem != "9b1aa1623058c6c2a662f0e407c55a2ee53a7955a52f1432fb84680610e29487":
        raise ValueError("The marked quantum product and single-graviton closure theorem differ")
    native, factor_rows = factors(repository)
    coverage_file = data / "level-coverage.json"
    product_file = data / "product-character-Sp3-3.json"
    exceptional_file = data / "restriction-G2.json"
    cartan = json.loads(product_file.read_bytes())
    if (cartan["group"], cartan["level"], cartan["spin"]) != ("Sp3",30,3):
        raise ValueError("The additional proper-product character belongs to another sector")
    cartan_products = {tuple(w):h for w,h in cartan["highest"]}
    certified = json.loads(coverage_file.read_bytes())
    results = []
    for previous in certified:
        group = previous["group"]
        checked = coverage(repository,data,group)
        if json.loads(json.dumps(checked)) != previous:
            raise ArithmeticError("The stored cohomology census differs from its native certificates")
        ordinary = defaultdict(Counter)
        complete = Counter()
        incomplete = []
        for b in checked["blocks"]:
            w, spin, h = tuple(b["weight"]), b["spin"], b["cohomology"]
            if h is None:
                h = cartan_products[w] if group == "Sp3" and spin == 3 else 0
                incomplete.append(dict(weight=w,spin=spin,permanent_lower=h))
            elif b["proper_product_quotient"] != 0 or b["fortuitous_quotient"] != 0:
                raise ArithmeticError("A classical block contains an unaccounted generator")
            else:
                complete[spin] += 1
            for v,m in flavour_weights(w).items():
                ordinary[spin][v] += h*m
        by_spin = {s:sum(row.values()) for s,row in sorted(ordinary.items())}
        weights = {(i,j,15-i-j) for i in range(16) for j in range(16-i)}
        if any(set(row) != weights for row in ordinary.values()):
            raise ArithmeticError("The ordinary flavour transport is incomplete")
        bounds = Counter(min(v) for v in weights)
        results.append(dict(group=group, fully_classified_nonempty=checked["solved"], nonempty=checked["nonempty"],
                            unclassified=incomplete, complete_positions_by_spin=dict(sorted(complete.items())),
                            outgoing_order_cutoffs=dict(sorted(bounds.items())), incoming_order_cutoff=0,
                            permanent_by_spin=by_spin, permanent_lower=sum(by_spin.values())))
    exceptional = json.loads(exceptional_file.read_bytes())
    if (exceptional["source"] != results[0]["permanent_lower"] or results[0]["group"] != "G2"
            or results[0]["unclassified"] or exceptional["source"]-exceptional["rank"] != exceptional["kernel"]):
        raise ArithmeticError("The independently computed exceptional restriction and cohomology disagree")
    return dict(kernel_sha256=theorem, native_words_sha256=native,
                inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (coverage_file,product_file,exceptional_file)},
                factor_decompositions=factor_rows, groups=results, exceptional_permanent_cartan_kernel=exceptional["kernel"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--kernel-source", type=Path, required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(),args.data,args.kernel_source)
    payload = (json.dumps(record,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify.read_bytes() != payload:
        raise ArithmeticError("The native factor or survival certificate differs")
    print([(g["group"],g["permanent_lower"]) for g in record["groups"]])
