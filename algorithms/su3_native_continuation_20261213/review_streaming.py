"""Independent determinant and scope checks for the registered streamed map.

The exact RowProfile source is compiled with undefined-behaviour checks and
tested against independent integer Bareiss determinants. A separate optional
instrumented replay records every literal row of the published length-three
pilot and checks both actual selected minors by integer elimination.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
SOURCE = PACKAGE / "streamed_cartan.cpp"


def determinant_integer(matrix):
    """Fraction-free integer determinant, independently of modular profiles."""
    n = len(matrix)
    if not n:
        return 1
    a = [list(row) for row in matrix]
    sign, previous = 1, 1
    for k in range(n-1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign *= -1
        value = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = value*a[i][j] - a[i][k]*a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
            a[i][k] = 0
        previous = value
    return sign*a[-1][-1]


def rank_modulo(matrix, width, prime):
    a = [[value % prime for value in row] for row in matrix]
    rank = 0
    for j in range(width):
        pivot = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[rank] = a[rank], a[pivot]
        inverse = pow(a[rank][j], -1, prime)
        normalized = [(value*inverse) % prime for value in a[rank]]
        for i in range(rank+1, len(a)):
            scale = a[i][j]
            if scale:
                a[i] = [(x-scale*y) % prime for x, y in zip(a[i], normalized)]
        rank += 1
    return rank


def check_minor(record, rows, width, prime):
    r = record["rank"]
    assert len(record["rows"]) == len(set(record["rows"])) == r
    assert len(record["columns"]) == len(set(record["columns"])) == r
    assert record["columns"] == sorted(record["columns"])
    assert all(0 <= i < len(rows) for i in record["rows"])
    assert all(0 <= i < width for i in record["columns"])
    matrix = [[rows[i][j] for j in record["columns"]] for i in record["rows"]]
    value = determinant_integer(matrix)
    assert value % prime == record["det"] != 0
    assert rank_modulo(rows, width, prime) == r
    return dict(rank=r, determinant_mod_prime=record["det"],
                integer_determinant_sha256=sha256(str(value).encode()).hexdigest())


def profile_controls(build):
    raw = SOURCE.read_text()
    profile = raw[raw.index("struct Tail {"):raw.index("int main(")]
    prefix = r'''
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>
using u32=std::uint32_t; using u64=std::uint64_t;
static u64 P;
static u64 mulm(u64 x,u64 y){return (x*y)%P;}
static u64 invm(u64 x){u64 z=1,n=P-2;while(n){if(n&1)z=mulm(z,x);x=mulm(x,x);n>>=1;}return z;}
static void print_indices(const std::vector<size_t>& x){std::cout<<'[';for(size_t i=0;i<x.size();++i){if(i)std::cout<<',';std::cout<<x[i];}std::cout<<']';}
'''
    suffix = r'''
int main(){size_t cases;std::cin>>cases;while(cases--){size_t height,width;std::cin>>P>>height>>width;RowProfile rows(width);for(size_t i=0;i<height;++i){std::vector<u32> row(width);for(auto& x:row)std::cin>>x;rows.insert(row,i);if(i+1==height/2){rows.print();std::cout<<'\n';}}if(height<2){rows.print();std::cout<<'\n';}rows.print();std::cout<<'\n';}}
'''
    harness = build / "row_profile.cpp"
    binary = build / "row_profile"
    harness.write_text(prefix+profile+suffix)
    subprocess.run(["c++", "-std=c++17", "-O2", "-fsanitize=undefined",
                    "-fno-sanitize-recover=all", str(harness), "-o", str(binary)], check=True,
                   capture_output=True, timeout=60)
    generator = random.Random(20261213)
    cases = []
    for prime in (1000003, 1000033):
        cases.extend((prime, width, matrix) for width, matrix in [
            (0, []), (0, [[]]), (3, [[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
            (3, [[0, 1, 0], [0, 0, 1], [1, 0, 0], [1, 1, 1]]),
            (4, [[prime-1]*4]*7)])
        for width in range(1, 14):
            for kind in range(4):
                height = width+5
                matrix = [[generator.randrange(prime) if generator.randrange(4) <= kind else 0
                           for _ in range(width)] for _ in range(height)]
                if kind == 0:
                    matrix[-1] = matrix[0][:]
                if kind == 1:
                    for row in matrix:
                        row[-1] = row[0]
                cases.append((prime, width, matrix))
    text = str(len(cases))+"\n"
    for prime, width, matrix in cases:
        text += f"{prime} {len(matrix)} {width}\n"
        text += "\n".join(" ".join(map(str, row)) for row in matrix)+"\n"
    completed = subprocess.run([str(binary)], input=text, capture_output=True, text=True,
                               check=True, timeout=60)
    output = [json.loads(row) for row in completed.stdout.splitlines()]
    assert len(output) == 2*len(cases)
    controls = []
    for i, (prime, width, matrix) in enumerate(cases):
        cut = len(matrix)//2 if len(matrix) >= 2 else len(matrix)
        first = check_minor(output[2*i], matrix[:cut], width, prime)
        final = check_minor(output[2*i+1], matrix, width, prime)
        controls.append(dict(prime=prime, width=width, height=len(matrix), prefix=first, final=final))
    return dict(cases=len(cases), exact_minors=len(output), controls=controls,
                sanitizers="undefined, no recovery", input_sha256=sha256(text.encode()).hexdigest())


def source_scope():
    # Weyl denominator multiplication on the independent ordinary cochain CSV.
    weights = [(1, 0, 5, 4, 4), (2, 0, 4, 4, 4), (1, 1, 4, 4, 4)]
    shifts = [(0, 0, 0, 1), (1, -1, 0, -1), (0, 1, -1, -1),
              (2, 0, -2, -1), (1, 1, -2, 1), (2, -1, -1, 1)]
    coefficients = {weight: Counter() for weight in weights}
    for weight in weights:
        for dotted in (0, 1):
            for a, b, c, sign in shifts:
                other = (weight[0]+dotted, weight[1]-dotted,
                         weight[2]+a, weight[3]+b, weight[4]+c)
                if min(other) >= 0:
                    coefficients[weight][other] += sign*(-1)**dotted
    required = set().union(*coefficients.values())
    table = defaultdict(Counter)
    source = ROOT / "algorithms/su_full_jet_census_20261206/data/su3-cochains.csv.gz"
    with gzip.open(source, "rt") as stream:
        for row in csv.DictReader(stream):
            weight = tuple(int(row[key]) for key in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            if weight in required:
                table[weight][int(row["Y"])] += int(row["finite"])
    imported = ROOT / "algorithms/su3_remaining_orbits_20261213/review_pr21_exact.py"
    spec = importlib.util.spec_from_file_location("independent_pr21_character", imported)
    characters = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(characters)
    shapes = ((5, 3, 3, 3), (4, 4, 3, 3), (4, 3, 3, 3, 1))
    result = []
    for weight in weights:
        dimensions = {length: sum(sign*table[other][length] for other, sign in coefficients[weight].items())
                      for length in range(1, 15)}
        copies = [sum(sign*characters.character(shape, other) for other, sign in coefficients[weight].items())
                  for shape in shapes]
        assert all(value >= 0 for value in dimensions.values())
        result.append(dict(weight=weight, complete_cochain_dimensions=dimensions,
                           source_diagram_copies=copies))
    return dict(csv_sha256=sha256(source.read_bytes()).hexdigest(), diagrams=shapes, weights=result)


def actual_pilot(repository, build):
    original = PACKAGE / "data/target-control-y3/attempt-001.stdout.json"
    saved = json.loads(original.read_bytes())
    native = repository / "algorithms/dual_singlets_20261118/taylor_hooks"
    registration = json.loads((PACKAGE / "REGISTRATION.json").read_bytes())
    for name, digest in registration["native_source_sha256"].items():
        assert sha256((native / name).read_bytes()).hexdigest() == digest
    assert sha256(SOURCE.read_bytes()).hexdigest() == registration["new_source_sha256"][SOURCE.name]
    source = SOURCE.read_text()
    source = "#include <fstream>\n" + source
    marker = "        std::copy(input.begin(), input.end(), row.begin());"
    assert source.count(marker) == 1
    source = source.replace(marker, marker + r'''
        static std::ofstream review_rows(std::getenv("WARD_REVIEW_ROWS"));
        review_rows << number;
        for (auto entry : input) review_rows << ' ' << entry;
        review_rows << '\n';
''')
    instrumented = build / "instrumented.cpp"
    binary = build / "instrumented"
    matrix_path = build / "literal_rows.txt"
    instrumented.write_text(source)
    subprocess.run(["c++", "-std=c++17", "-O2", "-I", str(native/"native"), "-I", str(native),
                    str(instrumented), "-o", str(binary)], check=True, capture_output=True, timeout=60)
    command = [str(binary), "SU3", *map(str, saved["sector"]), str(saved["length"]),
               str(saved["prime"]), str(saved["seed"]), "joint"]
    completed = subprocess.run(command, capture_output=True, text=True, check=True, timeout=60,
                               env={**os.environ, "WARD_REVIEW_ROWS": str(matrix_path)})
    replay = json.loads(completed.stdout)
    assert {k: v for k, v in saved.items() if k != "seconds"} == {k: v for k, v in replay.items() if k != "seconds"}
    rows = []
    for line in matrix_path.read_text().splitlines():
        index, *values = map(int, line.split())
        assert index == len(rows) and len(values) == saved["cochains"]
        rows.append(values)
    assert len(rows) == saved["joint_rows"]
    outgoing = check_minor(saved["outgoing"], rows[:saved["outgoing_rows"]], saved["cochains"], saved["prime"])
    joint = check_minor(saved["outgoing_and_Cartan"], rows, saved["cochains"], saved["prime"])
    return dict(pilot_sha256=sha256(original.read_bytes()).hexdigest(),
                native_source_sha256=registration["native_source_sha256"],
                instrumented_source_sha256=sha256(instrumented.read_bytes()).hexdigest(),
                all_row_sha256=sha256(matrix_path.read_bytes()).hexdigest(),
                cochains=saved["cochains"], outgoing_rows=saved["outgoing_rows"], joint_rows=saved["joint_rows"],
                outgoing=outgoing, outgoing_and_Cartan=joint)


def run(repository):
    with TemporaryDirectory(prefix="streamed-cartan-independent-review-") as temp:
        build = Path(temp)
        result = dict(streamed_source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
                      row_profile=profile_controls(build), source_scope=source_scope(),
                      signed_int64_bound=8000000*(1000033-1)**2,
                      signed_int64_maximum=2**63-1, score_change=0)
        assert result["signed_int64_bound"] < result["signed_int64_maximum"]
        if repository:
            result["literal_pilot_replay"] = actual_pilot(repository, build)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.repository)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({"profile_cases": result["row_profile"]["cases"],
                      "profile_minors": result["row_profile"]["exact_minors"],
                      "literal_pilot": result.get("literal_pilot_replay"), "score_change": 0}))
