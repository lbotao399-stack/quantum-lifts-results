"""Factor the 27 second-profile conditions through the full first source of SU(3) R-007."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, nmod_mat
import numpy as np

from action import PRIME
from native_projection import assemble
from quantum_components import independent_minor
from shared_targets import read,write
from source_separators import read_stages,selected_combination


def calculate(repository,native,exact,charts,cache,quotient,out):
    sys.path.insert(0,str(repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"))
    import sp_environment
    first = read_stages(repository,charts,cache,13)
    pivots = sorted(int(i) for st in first for i in st["pivots"])
    packet = quotient/"joint-quotient.json.gz"
    header = read(quotient/"joint-quotient.json")
    if sha256(packet.read_bytes()).hexdigest()!=header["data_sha256"] or len(pivots)!=18003:
        raise ValueError("The first source basis or the rational second quotient differs")
    data = read(packet)
    width = header["full_quotient_dimension"]
    coeff = {i:(d,row) for i,d,row in data["first_coefficients"] if any(row)}
    raw = np.zeros((width,28311),dtype=np.int64)
    for i,(d,row) in coeff.items():
        inv = pow(d,-1,PRIME)
        raw[:,i] = [(n%PRIME)*inv%PRIME for n in row]
    support = [i for i in pivots if i in coeff]
    minor = independent_minor(raw[:,support],np.asarray(support))
    chosen = minor["free_variables"]
    if minor["rank"] != width:
        raise ArithmeticError("The transfer is not onto the computed classical quotient")
    square = fmpq_mat([[fmpq(v,coeff[i][0]) for v in coeff[i][1]] for i in chosen]).transpose()
    section = square.inv()
    if square*section != fmpq_mat([[int(i==j) for j in range(width)] for i in range(width)]):
        raise ArithmeticError("The rational first-source section fails its defining equations")
    # The other basis sources can be projected into the kernel by subtracting
    # this section times their exact quotient coordinates.
    out.mkdir(parents=True,exist_ok=True)
    rational = {"first_image_basis":pivots,"nonzero_basis_pairings":[[i,*coeff[i]] for i in support],
                "section_variables":chosen,"section_rows":[[str(v) for v in row] for row in section.tolist()],
                "section_minor_determinant":str(square.det()),"section_minor_mod_1000033":minor["determinant"]}
    write(out/"rational.json.gz",rational)
    def action(st):
        target = st["target"]
        a,ids,_,_ = assemble(repository,native/f"target-{target:02}",target,exact,1,stream=True)
        return a,ids
    first_weights = selected_combination(raw,first,action)
    fields = {}
    summaries = []
    for st,weights in zip(first,first_weights,strict=True):
        field = np.zeros((st["width"],width),dtype="<u4")
        field[st["selected"]] = weights.T
        fields[f"e1_t{st['target']:02}"] = field
        summaries.append({"order":1,"target":st["target"],"nonzero_coefficients":int(np.count_nonzero(field))})
    for ev in data["evaluations"]:
        t = ev["target"]
        a,ids,_,_ = assemble(repository,native/f"second-target-{t:02}",t,exact,2,stream=True)
        needed = {i:j for j,i in enumerate(ev["pivot_variables"])}
        coordinates = ev["evaluations"]
        selected = np.empty((len(needed),len(coordinates)),dtype=np.int32)
        found = set()
        for start,block in a.blocks:
            for offset,i in enumerate(ids[start:start+len(block)]):
                if int(i) in needed:
                    selected[needed[int(i)]] = block[offset,coordinates]
                    found.add(int(i))
        if found != needed.keys():
            raise ArithmeticError("Missing second target basis variable")
        active = ev["conditions"]
        rhs = np.zeros((len(needed),len(active)),dtype=np.int32)
        for j,row in ev["pivot_pairings"]:
            rhs[j] = [row[h] for h in active]
        local = nmod_mat(selected.tolist(),PRIME).solve(nmod_mat(rhs.tolist(),PRIME))
        field = np.zeros((a.shape[0],width),dtype="<u4")
        field[np.ix_(coordinates,active)] = np.asarray(local.tolist(),dtype="<u4")
        fields[f"e2_t{t:02}"] = field
        summaries.append({"order":2,"target":t,"nonzero_coefficients":int(np.count_nonzero(field))})
    np.savez_compressed(out/"evaluations.npz",**fields)
    result = {"first_image_dimension":len(pivots),"transferred_conditions":width,
              "kernel_dimension":len(pivots)-width,"nonzero_first_basis_columns":len(support),
              "joint_image_rank":len(pivots)+sum(len(e["pivot_variables"]) for e in data["evaluations"])-width,
              "section_minor":str(square.det()),"section_minor_mod_1000033":minor["determinant"],
              "native_transfer_support":summaries,"rational_sha256":sha256((out/"rational.json.gz").read_bytes()).hexdigest(),
              "evaluation_archive_sha256":sha256((out/"evaluations.npz").read_bytes()).hexdigest()}
    write(out/"result.json",result)
    print(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","native","exact","charts","cache","quotient","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a = p.parse_args()
    calculate(a.repository,a.native,a.exact,a.charts,a.cache,a.quotient,a.out)
