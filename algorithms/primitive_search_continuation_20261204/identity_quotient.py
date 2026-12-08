#!/usr/bin/env python3
"""Exact connecting-map solve using complete finite trace-identity spaces.

When the complete formal middle cohomology vanishes, finite middle cohomology
is (I_next intersect im Q0) / Q0(I_middle). The target stable cohomology is
retained: no assumption that every closed target identity is exact is made.
This script constructs the intersection by an exact sparse component solve.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import pickle
import resource
import sys
import time

import numpy as np
from flint import fmpq_mat, fmpz_mat, nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3 import BASE_PRIME, crt_extend, primes, reconstruct_rows, exact_detectors


def log(event, **data):
    print(json.dumps(dict(event=event, **data)), flush=True)


def dump(path, payload):
    path.write_bytes(gzip.compress(pickle.dumps(payload, protocol=5), mtime=0))


def load(path):
    return pickle.loads(gzip.decompress(path.read_bytes()))


def components(rows):
    parent = list(range(len(rows)))
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    first = {}
    for i, row in enumerate(rows):
        for word in row:
            if word in first:
                a,b = root(i),root(first[word])
                if a != b:
                    parent[a] = b
            else:
                first[word] = i
    groups = defaultdict(list)
    for i,row in enumerate(rows):
        if row:
            groups[root(i)].append(i)
    return sorted(groups.values(), key=lambda ids: ids[0])


def solve_component(square, targets):
    """Solve all supplied rational systems; verify every equation over Q."""
    if not targets:
        return [], []
    assert square.shape[0] == square.shape[1]
    integer, denominators = native.clear_rows(targets)
    width = square.shape[0]
    rhs = np.zeros((len(targets),width),dtype=np.int64)
    for i,row in enumerate(integer):
        for j,value in row.items():
            rhs[i,j] = value
    square_rows = [{int(j):int(value) for j,value in zip(square[i].indices,square[i].data)}
                   for i in range(width)]
    accumulated,modulus,receipts = None,1,[]
    for prime in primes():
        a = nmod_mat(square.toarray().T.tolist(),prime)
        b = nmod_mat(rhs.T.tolist(),prime)
        residues = np.asarray(a.solve(b).transpose().tolist(),dtype=np.int64)
        if accumulated is None:
            accumulated,modulus = residues,prime
        else:
            accumulated,modulus = crt_extend(accumulated,modulus,residues,prime)
        receipts.append(prime)
        try:
            answers = reconstruct_rows(accumulated,modulus)
        except ValueError:
            continue
        if any(native.combine(square_rows,row) != expected
               for row,expected in zip(answers,integer)):
            continue
        return [{j:value/denominator for j,value in row.items()}
                for row,denominator in zip(answers,denominators)],receipts
    raise AssertionError("unreachable")


def project_images(formal, rank_record, target_rows, output):
    images = formal["images"]
    matrix,words = native.sparse_matrix(images)
    word_ids = {word:i for i,word in enumerate(words)}
    groups = components(images)
    assert len(groups) == len(rank_record["components"])
    residuals = [dict(row) for row in target_rows]
    preimages = [Counter() for row in target_rows]
    offset,receipts = 0,[]
    for number,(ids,record) in enumerate(zip(groups,rank_record["components"])):
        dimension = record["rank"]
        selected_rows = rank_record["rows"][offset:offset+dimension]
        selected_columns = rank_record["columns"][offset:offset+dimension]
        assert set(selected_rows).issubset(ids)
        support = {word for i in ids for word in images[i]}
        assert all(words[j] in support for j in selected_columns)
        offset += dimension
        pivot_ids = {words[j]:i for i,j in enumerate(selected_columns)}
        active = [i for i,row in enumerate(target_rows) if set(row).intersection(pivot_ids)]
        if not active:
            continue
        targets = [{pivot_ids[word]:value for word,value in target_rows[i].items() if word in pivot_ids}
                   for i in active]
        square = matrix[np.ix_(selected_rows,selected_columns)]
        answers,moduli = solve_component(square,targets)
        for index,answer in zip(active,answers):
            for position,value in answer.items():
                source = selected_rows[position]
                preimages[index][source] += value
                for word,coefficient in images[source].items():
                    residuals[index][word] = residuals[index].get(word,0) - value*coefficient
            residuals[index] = {word:value for word,value in residuals[index].items() if value}
            assert not any(residuals[index].get(words[j],0) for j in selected_columns)
        receipt = dict(component=number,source_rows=len(ids),rank=dimension,
                       target_relations=len(active),reconstruction_primes=moduli,
                       all_pivot_equations_exact=True)
        receipts.append(receipt)
        if dimension >= 100:
            log("exact_component_projected",**receipt)
    assert offset == rank_record["rank"]
    assert all(not any(row.get(words[j],0) for j in rank_record["columns"]) for row in residuals)
    result = dict(residuals=residuals,preimages=[dict(row) for row in preimages],
                  component_receipts=receipts,complete_target_stable_quotient_retained=True)
    dump(output/"identity-projection.pkl.gz",result)
    return result


def read_relations(directory,length,formal):
    found = sorted(directory.glob(f"relations-Y{length}-block*.pkl.gz"))
    records = [load(path) for path in found]
    assert len(records) == len(formal["groups"]), "All blocks are mandatory."
    assert {record["skeleton"] for record in records} == set(formal["groups"])
    rows = []
    for record in records:
        assert record["proof"]["passed"]
        rows.extend(record["polynomials"])
    return rows, [dict(path=str(path),sha256=native.sha256(path)) for path in found]


def read_pfaffian(path,length,formal,rank):
    record = json.loads(gzip.decompress(path.read_bytes()))
    assert record["passed"] and record["length"] == length and record["rank"] == rank
    assert tuple(record["weight"]) == tuple(formal["weight"])
    assert record["formal_dimension"] == len(formal["rows"])
    rows = [{native.decoded(word):Fraction(value) for value,word in row}
            for row in record["relations"]]
    assert len(rows) == record["generated_relation_dimension"] == record["required_relation_dimension"]
    return rows,[dict(path=str(path),sha256=native.sha256(path),
                     identity_proof_input="symplectic Pfaffian rank identity and complete character deficit")]


def run(work,relations,output,centre=11,rank=4,middle_pfaffian=None,target_pfaffian=None):
    output.mkdir(parents=True,exist_ok=True)
    start,cpu = time.monotonic_ns(),time.process_time_ns()
    middle = load(work/f"formal-Y{centre}.pkl.gz")
    following = load(work/f"formal-Y{centre+1}.pkl.gz")
    incoming_rank = json.loads((work/f"formal-rank-Y{centre-1}.json").read_text())
    outgoing_rank = json.loads((work/f"formal-rank-Y{centre}.json").read_text())
    assert incoming_rank["rank"]+outgoing_rank["rank"] == len(middle["rows"])
    target_identities,target_inputs = (read_pfaffian(target_pfaffian,centre+1,following,rank)
        if target_pfaffian else read_relations(relations,centre+1,following))
    if (output/"identity-projection.pkl.gz").exists():
        projection = load(output/"identity-projection.pkl.gz")
    else:
        projection = project_images(middle,outgoing_rank,target_identities,output)
    # A kernel of the complete projection is exactly I_next intersect im Q0.
    residuals,denominators = native.clear_rows(projection["residuals"])
    matrix,words = native.sparse_matrix(residuals)
    kernel,dimension = fmpz_mat(matrix.toarray().T.tolist()).nullspace()
    combinations = []
    representatives = []
    defects = []
    for column in range(dimension):
        row = {i:Fraction(int(kernel[i,column])*denominators[i])
               for i in range(len(residuals)) if kernel[i,column]}
        combinations.append(row)
        source_coefficients = native.combine(projection["preimages"],row)
        representative = native.combine(middle["rows"],source_coefficients)
        defect = native.combine(target_identities,row)
        assert native.q(representative) == defect
        representatives.append(representative)
        defects.append(defect)
    projection_result = dict(target_identity_dimension=len(target_identities),
                             exact_projection_rank=len(target_identities)-dimension,
                             complete_intersection_dimension=dimension,
                             representatives=representatives,defects=defects,
                             coefficients=combinations,input_hashes=target_inputs)
    dump(output/"identity-intersection.pkl.gz",projection_result)
    log("complete_exact_identity_intersection",target_identities=len(target_identities),
        exact_projection_rank=len(target_identities)-dimension,intersection=dimension)
    source_identities,source_inputs = (read_pfaffian(middle_pfaffian,centre,middle,rank)
        if middle_pfaffian else read_relations(relations,centre,middle))
    identity_images = [native.q(row) for row in source_identities]
    # Work only in the exact target-identity space, with every homogeneous
    # middle identity retained. Select candidate classes by the joint rank.
    integral,clearing = native.clear_rows(identity_images+defects)
    combined,all_words = native.sparse_matrix(integral)
    selected = native.pivots(nmod_mat(combined.toarray().T.tolist(),BASE_PRIME))
    chosen = [i-len(identity_images) for i in selected if i>=len(identity_images)]
    cycles = [representatives[i] for i in chosen]
    duals,dual_words,dual_proof = exact_detectors(identity_images,cycles)
    exact_identity_rank = dual_proof["identity_image_rank_over_Q"]
    assert exact_identity_rank+len(chosen) == dimension
    result = dict(passed=True,group=f"Sp({rank})=USp({2*rank})",native_dotted_first_weight=list(middle["weight"]),
                  length=centre,field="Q",formal_dimension=len(middle["rows"]),
                  stable_incoming_rank=incoming_rank["rank"],stable_outgoing_rank=outgoing_rank["rank"],
                  stable_middle_cohomology_dimension=0,
                  complete_source_identity_dimension=len(source_identities),
                  complete_target_identity_dimension=len(target_identities),
                  target_identity_intersection_dimension=dimension,
                  target_identity_projection_rank=len(target_identities)-dimension,
                  source_identity_image_rank=exact_identity_rank,
                  complete_finite_cohomology_dimension=len(chosen),
                  complete_fortuitous_quotient_dimension=len(chosen),
                  cycle_terms=list(map(len,cycles)),
                  proper_product_or_descendant_quotient_decided=False,
                  primitive_family_or_score_claim=False,
                  all_homogeneous_classical_freedom_retained=True,
                  complete_target_stable_quotient_retained=True,
                  elapsed_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                  max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  target_inputs=target_inputs,source_inputs=source_inputs,
                  code_sha256=native.sha256(__file__))
    dump(output/"cohomology-certificate.pkl.gz",dict(result=result,cycles=cycles,
         duals=duals,dual_words=dual_words,dual_proof=dual_proof,chosen_indices=chosen))
    native.save_json(output/"result.json",result)
    log("complete_finite_classical_quotient",**result)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--relations",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--centre",type=int,default=11)
    parser.add_argument("--rank",type=int,default=4)
    parser.add_argument("--middle-pfaffian",type=Path)
    parser.add_argument("--target-pfaffian",type=Path)
    args=parser.parse_args()
    assert args.rank >= 2
    assert args.relations or (args.middle_pfaffian and args.target_pfaffian)
    run(args.work,args.relations,args.output,args.centre,args.rank,
        args.middle_pfaffian,args.target_pfaffian)
