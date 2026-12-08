"""Determine which of the fourteen-target SU3 coefficient assignments extend to targets 28 and 29."""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mat, nmod_mat

from action import PRIME
from check_projection import indices
from eliminate import chunks, directions, inventory
from shared_targets import read, units, write


def incidence(matrices, offsets):
    return {i for kind,source,_,n,_,_ in matrices
            for i in range(offsets[kind][source],offsets[kind][source]+n)}


def restricted_chart(folder, admitted, export_kernel):
    local = read(folder/"result.json")
    rows = [(i,d,row) for i,d,row in units(folder,local) if i in admitted]
    if {i for i,_,_ in rows} != admitted:
        raise ValueError("A requested native direction is absent from the local chart")
    matrix = nmod_mat([[v % PRIME for v in row] for _,_,row in rows],PRIME)
    rr, rank = matrix.transpose().rref()
    selected = directions(rr,rank)
    full = [rows[i][2] for i in selected]
    rc, _ = nmod_mat([[v % PRIME for v in row] for row in full],PRIME).rref()
    columns = directions(rc,rank)
    others = sorted(set(range(local["rational_rank"])) - set(columns))
    if not export_kernel and others:
        raise ArithmeticError("The private variables do not span this whole target")
    covectors = []
    if others:
        square = fmpz_mat([[row[j] for j in columns] for row in full])
        omitted = fmpz_mat([[row[j] for j in others] for row in full])
        num, den = square.solve(omitted).numer_denom()
        for h, j in enumerate(others):
            vector = [0]*local["rational_rank"]
            for k, col in enumerate(columns):
                vector[col] = -int(num[k,h])
            vector[j] = int(den)
            divisor = gcd(*vector)*(1 if den > 0 else -1)
            covectors.append([v//divisor for v in vector])
        dual = fmpz_mat(covectors).transpose()
        for start in range(0,len(rows),32):
            tests = fmpz_mat([row for _,_,row in rows[start:start+32]])*dual
            if any(tests.entries()):
                raise ArithmeticError("A proposed rational annihilator has a nonzero pairing")
    return {"variables":len(rows),"rank":rank,"selected_variables":[rows[i][0] for i in selected],
            "distinguished_local_coordinates":others, "covectors":covectors}


def verify_native(package,actions,expected,folder,admitted,packet):
    """Test the lower minor and all dual pairings independently on uneliminated actions."""
    local = read(folder/"result.json")
    sources = {}
    for block in inventory(package,actions,expected,2,local["target"],False):
        for start,_,values in chunks(block):
            for i,row in enumerate(values,start):
                sources[i] = row.tolist()
    selected = [sources[i] for i in packet["selected_variables"]]
    matrix = nmod_mat(selected,PRIME)
    reduced, rank = matrix.rref()
    columns = directions(reduced,rank)
    determinant = int(nmod_mat([[row[j] for j in columns] for row in selected],PRIME).det())
    if rank != packet["rank"] or not determinant:
        raise ArithmeticError("The original evaluation minor is singular")
    if packet["covectors"]:
        pivs, coords = local["pivot_variables"],local["pivot_evaluations"]
        square = nmod_mat([[sources[i][j] for j in coords] for i in pivs],PRIME)
        weights = nmod_mat([[v % PRIME for v in row] for row in packet["covectors"]],PRIME).transpose()
        dual = square.solve(weights)
        native = nmod_mat([[sources[i][j] for j in coords] for i in sorted(admitted)],PRIME)
        if any((native*dual).entries()):
            raise ArithmeticError("A rational condition fails on an original unrestricted evaluation row")
    return {"rank":rank,"determinant":determinant,"selected_evaluations":columns,
            "dual_pairings":len(admitted)*len(packet["covectors"])}


def calculate(repository, actions, prior, extended, target28, target29, output):
    package = repository/"algorithms/su3_independent_prime_20261118"
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    original = {(t["equation"],t["target"]):t for t in ref["targets"]}
    offsets = {k:indices(package,2,k) for k in ("first","second_Q0","second_Q1")}
    before, after = read(prior/"result.json"), read(extended/"result.json")
    targets = [tuple(t) for t in before["targets"]]
    if after["targets"] != before["targets"]+[[2,28],[2,29]]:
        raise ValueError("Supply the same fourteen targets followed by 28 and 29")
    earlier = set().union(*(incidence(original[t]["matrices"],offsets) for t in targets))
    if earlier != set(read(prior/"chart.json.gz")["active"]):
        raise ArithmeticError("The earlier chart omits an original variable")
    active28,active29 = [incidence(original[2,t]["matrices"],offsets) for t in (28,29)]
    selected = [active28-earlier,active29-earlier-active28]
    records = []
    for t,folder,admitted in zip((28,29),(target28,target29),selected,strict=True):
        local = restricted_chart(folder,admitted,t == 28)
        review = verify_native(package,actions,original[2,t],folder,admitted,local)
        records.append({"target":t,"chart":local,"original_evaluations":review})
    if after["joint_rational_rank"]-before["joint_rational_rank"] != sum(after["target_ranks"][-2:]):
        raise ArithmeticError("The new targets have additional shared Ward conditions")
    fresh = len((active28|active29)-earlier)
    rank = sum(r["chart"]["rank"] for r in records)
    defect = sum(after["target_ranks"][-2:])-rank
    previous_dimension = len(earlier)-before["joint_rational_rank"]
    result = {"previous_variables":len(earlier),"previous_affine_dimension":previous_dimension,
              "new_variables":fresh,"rank_on_new_variables":rank,"compatibility_codimension":defect,
              "extendible_previous_dimension":previous_dimension-defect,"fixed_previous_fibre":fresh-rank,
              "joint_active_affine_dimension":after["active_free_variables"]}
    if previous_dimension-defect+fresh-rank != after["active_free_variables"]:
        raise ArithmeticError("The affine dimensions do not add")
    output.mkdir(parents=True,exist_ok=True)
    path = output/"extension-covectors.json.gz"
    write(path,records)
    result["payload_sha256"] = sha256(path.read_bytes()).hexdigest()
    write(output/"extension.json",result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("repository","actions","prior","extended","target28","target29","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    a = p.parse_args()
    print(json.dumps(calculate(a.repository,a.actions,a.prior,a.extended,a.target28,a.target29,a.out),indent=2))
