"""Recover complete native equations and continue with exact integer certificates.
Modular arithmetic selects candidate literal rows only; acceptance is over Q
by an integer identity on EVERY original row and EVERY original column.
"""
import argparse
import json
import random
import shutil
from pathlib import Path
from time import monotonic_ns
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
import full_raw_row_equations as old

PRIMES = (1000003, 1000033, 1048571)
original_independent_rows = old.independent_rows

def certified_rows(M, primes=PRIMES):
    nr, nc = M.nrows(), M.ncols()
    if not nr or not nc:
        return original_independent_rows(M)
    # R = diag(scales) M. No row or column is discarded.
    scales = []
    R = fmpz_mat(nr, nc)
    for i in range(nr):
        nums, d = fmpq_mat([[M[i,j] for j in range(nc)]]).numer_denom()
        assert d > 0
        scales.append(d)
        for j in range(nc):
            R[i,j] = nums[0,j]
    for p in primes:
        F = nmod_mat(nr,nc,[int(R[i,j] % p) for i in range(nr) for j in range(nc)],p)
        T, rank = F.transpose().rref()
        selected = old.pivot_columns(T,rank)
        del T
        if rank == 0:
            if all(not R[i,j] for i in range(nr) for j in range(nc)):
                return [],[],fmpq_mat(0,nc),fmpq(1),nr*nc
            continue
        BF = nmod_mat([[int(F[i,j]) for j in range(nc)] for i in selected],p)
        H, r = BF.rref()
        assert r == rank
        pivots = old.pivot_columns(H,rank)
        del H, BF, F
        BI = fmpz_mat([[R[i,j] for j in range(nc)] for i in selected])
        C = fmpz_mat([[BI[i,j] for j in pivots] for i in range(rank)])
        # Compute an integer numerator of the exact inverse only once.
        A, d = fmpq_mat(C).inv().numer_denom()
        assert d > 0
        assert C*A == fmpz_mat([[d if i==j else 0 for j in range(rank)] for i in range(rank)])
        K = A*BI
        assert fmpz_mat([[K[i,j] for j in pivots] for i in range(rank)]) == fmpz_mat([[d if i==j else 0 for j in range(rank)] for i in range(rank)])
        # Independent acceptance: for every literal row, R_J A BI = d R.
        # A bad prime is a failed proposal, NOT a rank decision.
        accepted = True
        for lo in range(0,nr,128):
            hi = min(nr,lo+128)
            RJ = fmpz_mat([[R[i,j] for j in pivots] for i in range(lo,hi)])
            RR = fmpz_mat([[R[i,j] for j in range(nc)] for i in range(lo,hi)])
            if RJ*K != RR*d:
                accepted = False
                break
        if not accepted:
            continue
        denominator = 1
        for i in selected:
            denominator *= scales[i]
        det = fmpq(C.det(),denominator)
        assert det
        B = fmpq_mat([[M[i,j] for j in range(nc)] for i in selected])
        return selected,pivots,B,det,nr*nc
    # Guarantees completeness even if every selected prime is exceptional.
    return original_independent_rows(M)

def controls():
    rng = random.Random(20261214)
    tests = [fmpq_mat(0,3), fmpq_mat(4,0), fmpq_mat(3,5),
             fmpq_mat([[1,0,0],[0,PRIMES[0],0],[1,PRIMES[0],0]]),
             fmpq_mat([[fmpq(1,PRIMES[0]),0],[0,fmpq(2,3)],[fmpq(1,PRIMES[0]),fmpq(2,3)]])]
    for m,n,r in [(4,7,2),(8,3,3),(12,11,5),(3,9,3),(10,10,10)]:
        for _ in range(6):
            L=fmpq_mat([[fmpq(rng.randrange(-9,10),rng.randrange(1,12)) for j in range(r)] for i in range(m)])
            R=fmpq_mat([[fmpq(rng.randrange(-9,10),rng.randrange(1,12)) for j in range(n)] for i in range(r)])
            tests.append(L*R)
    comparisons=0
    for M in tests:
        s,j,B,d,n=certified_rows(M)
        os,oj,OB,od,on=original_independent_rows(M)
        assert len(s)==len(os) and n==on
        assert B==fmpq_mat(len(s),M.ncols(),[M[i,k] for i in s for k in range(M.ncols())])
        if s:
            minor=fmpq_mat([[B[i,k] for k in j] for i in range(len(s))])
            assert minor.det()==d and d
            rhs=fmpq_mat([[M[i,k] for k in j] for i in range(M.nrows())])
            assert minor.transpose().solve(rhs.transpose()).transpose()*B==M
        else:
            assert M==fmpq_mat(M.nrows(),M.ncols())
        comparisons+=n
    # Deliberately restrict to the bad prime: exact fallback must recover rank 2.
    assert len(certified_rows(tests[3],(PRIMES[0],))[0])==2
    print(json.dumps(dict(control_passed=True,matrices=len(tests),exact_positions=comparisons,bad_prime_fallback=True)),flush=True)

def recover(args, expected):
    label=old.labelstr(tuple(expected["output"]))
    receipts=list(args.previous.rglob(label+".receipt.json"))
    assert len(receipts)==1
    rec=json.loads(receipts[0].read_text())
    source=receipts[0].with_name(label+".equations.jsonl.gz")
    assert rec["passed"] and rec["output"]==expected["output"]
    for k in ("original_equations","independent_literal_equations","reconstruction_checks"):
        assert rec[k]==expected[k]
    keys=("spectator","copies","rows","columns","independent_rows")
    assert [{k:r[k] for k in keys} for r in rec["spectator_records"]]==expected["spectator_records"]
    assert old.digest(source)==rec["equations_sha256"]
    # Read and validate the complete packet rather than a partial gzip stream.
    import gzip
    with gzip.open(source,"rt") as f:
        for r in rec["spectator_records"]:
            v=json.loads(next(f))
            assert v["output"]==expected["output"] and v["spectator_index"]==r["spectator"]
            assert v["copies"]==r["copies"] and v["raw_columns"]==r["columns"]
            assert len(v["original_row_labels"])==r["rows"]
            assert len(v["selected_literal_rows"])==len(v["minor_columns"])==r["independent_rows"]
            assert v["minor_determinant"]==r["minor_determinant"] and old.q(v["minor_determinant"])
        assert not f.read().strip()
    shutil.copyfile(source,args.output/source.name)
    shutil.copyfile(receipts[0],args.output/receipts[0].name)
    print(json.dumps(dict(recovered_output=expected["output"],equations_sha256=rec["equations_sha256"])),flush=True)
    return rec

def main():
    start=monotonic_ns()
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","matrix","extra","full-review","work","output","previous","recovery"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--shard",required=True,type=int,choices=range(4))
    p.add_argument("--subshard",required=True,type=int,choices=range(3))
    args=p.parse_args()
    controls()
    review=json.loads(args.full_review.read_text())
    assert review["passed"] and all(review[k]==n for k,n in old.GLOBAL.items())
    assert review["independent_rows"]==6818346 and review["matrix_sha256"]==old.MATRIX
    assert old.digest(args.matrix)==old.MATRIX and old.digest(args.ghost)==old.GHOST and old.digest(args.rows)==old.ROWS
    assert old.digest(args.extra)==review["extra_sha256"]
    inputs,routes,_=old.load(args)
    types=old.types_from_extra(args.extra)
    all_outputs=sorted({mu for rs in routes.values() for mu,(nc,g) in rs.items() if g})
    assert len(all_outputs)==72
    shard=all_outputs[args.shard::4]
    manifest=json.loads(args.recovery.read_text())
    assert manifest["run_id"]==49421613032 and len(manifest["shards"])==4
    previous=manifest["shards"][args.shard]
    assert previous["shard"]==args.shard
    complete={tuple(v["output"]):v for v in previous["completed_before_next_output"]}
    assert set(complete)<=set(shard)
    restored=sorted(complete)[args.subshard::3]
    chosen=[mu for mu in shard if mu not in complete][args.subshard::3]
    args.output.mkdir(parents=True,exist_ok=False)
    args.work.mkdir(parents=True,exist_ok=False)
    receipts=[]
    for mu in restored:
        receipts.append(recover(args,complete[mu]))
    old.independent_rows=certified_rows
    if chosen:
        counts=old.stage(args,inputs,routes,types,chosen)
        for mu in chosen:
            rec=old.output_equations(args,mu,routes,types,counts[mu])
            receipts.append(rec)
            (args.output/(old.labelstr(mu)+".receipt.json")).write_text(json.dumps(rec,indent=2)+"\n")
    result=dict(passed=True,scope="Complete raw differentiated-scalar original equations only; transfer and matter not solved",
        shard=args.shard,subshard=args.subshard,outputs=sorted(restored+chosen),recovered=restored,computed=chosen,all_output_labels=all_outputs,
        output_receipts=[dict(output=v["output"],factor_rows=v["factor_rows"],equations_sha256=v["equations_sha256"]) for v in receipts],
        matrix_sha256=old.MATRIX,full_review_sha256=old.digest(args.full_review),
        source_sha256=old.digest(Path(__file__)),elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    (args.output/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    main()
