"""Complete native F4 rows with p-adic RHS proposals and exact verification.

The modular minor is a proposal only.  The exact integer block identities
certify all original rows/columns, with no change to any native unknown.
"""
import argparse
import json
import random
from pathlib import Path
from time import monotonic_ns

from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
import full_raw_row_equations as old
import resume_raw_row_equations as previous

PRIMES = previous.PRIMES

from math import gcd, isqrt

# All p-adic results are only proposals until exact integer verification.
LIFT_STATS = dict(batches=0, reconstructed=0, fallback=0, lift_steps=0)

def rational_reconstruct(value, modulus):
    value = int(value) % modulus
    bound = isqrt(modulus // 2)
    r, s, t, u = modulus, value, 0, 1
    while s > bound:
        q, rem = divmod(r,s)
        r,s,t,u = s,rem,u,t-q*u
    if u < 0:
        s,u = -s,-u
    if not 0 < u <= bound or abs(s) > bound or gcd(s,u) != 1 or (s-value*u) % modulus:
        return None
    return fmpq(s,u)

def modular_matrix(A,p):
    return nmod_mat(A.nrows(),A.ncols(),
                    [int(A[i,j]%p) for i in range(A.nrows()) for j in range(A.ncols())],p)

def lift_solve(system, rhs, inverse, p, system_q):
    """Use one fixed modular inverse for all batches; accept only exact Q solves."""
    LIFT_STATS["batches"] += 1
    n,k = rhs.nrows(),rhs.ncols()
    X = fmpz_mat(n,k)
    modulus = 1
    for step in range(1,17):
        residual = rhs-system*X
        digits=[]
        for i in range(n):
            for j in range(k):
                v=int(residual[i,j])
                assert v % modulus == 0
                digits.append((v//modulus)%p)
        correction = inverse*nmod_mat(n,k,digits,p)
        for i in range(n):
            for j in range(k):
                X[i,j] += modulus*int(correction[i,j])
        modulus *= p
        LIFT_STATS["lift_steps"] += 1
        if step not in (1,2,4,8,16):
            continue
        vals=[]
        failed=False
        for i in range(n):
            for j in range(k):
                a=rational_reconstruct(X[i,j],modulus)
                if a is None:
                    failed=True
                    break
                vals.append(a)
            if failed:
                break
        if failed:
            continue
        U,d=fmpq_mat(n,k,vals).numer_denom()
        if d>0 and system*U==rhs*d:
            LIFT_STATS["reconstructed"] += 1
            return U,d
    LIFT_STATS["fallback"] += 1
    U,d=system_q.solve(fmpq_mat(rhs)).numer_denom()
    assert d>0 and system*U==rhs*d
    return U,d



def sub(M, rows, cols):
    return fmpz_mat(len(rows),len(cols),[M[i,j] for i in rows for j in cols])

def blocked_rows(M, primes=PRIMES, block=16, row_batch=64):
    nr,nc=M.nrows(),M.ncols()
    if not nr or not nc:
        return [],[],fmpq_mat(0,nc),fmpq(1),nr*nc
    R=fmpz_mat(nr,nc)
    scales=[]
    for i in range(nr):
        nums,d=fmpq_mat(1,nc,[M[i,j] for j in range(nc)]).numer_denom()
        assert d>0
        scales.append(d)
        for j in range(nc):
            R[i,j]=nums[0,j]
    for p in primes:
        F=nmod_mat(nr,nc,[int(R[i,j]%p) for i in range(nr) for j in range(nc)],p)
        T,rank=F.transpose().rref()
        selected=old.pivot_columns(T,rank)
        del T
        if not rank:
            del F
            if all(not R[i,j] for i in range(nr) for j in range(nc)):
                return [],[],fmpq_mat(0,nc),fmpq(1),nr*nc
            continue
        H,rr=nmod_mat(rank,nc,[int(F[i,j]) for i in selected for j in range(nc)],p).rref()
        assert rr==rank
        pivots=old.pivot_columns(H,rank)
        del H,F
        si,sj=set(selected),set(pivots)
        others_i=[i for i in range(nr) if i not in si]
        others_j=[j for j in range(nc) if j not in sj]
        C=sub(R,selected,pivots)
        accepted=True
        # The selected rows and pivot columns satisfy the identities by
        # construction and by the checked solve. Only the complementary
        # rectangle needs an explicit residual multiplication. Choose
        # the smaller number of right-hand sides, NOT a smaller domain.
        if others_i and others_j:
            by_columns=len(others_j)<=len(others_i)
            system=C if by_columns else C.transpose()
            system_q=fmpq_mat(system)
            inverse=modular_matrix(system,p).inv()
            rhs_indices=others_j if by_columns else others_i
            for lo in range(0,len(rhs_indices),block):
                part=rhs_indices[lo:lo+block]
                rhs=sub(R,selected,part) if by_columns else sub(R,part,pivots).transpose()
                X,d=lift_solve(system,rhs,inverse,p,system_q)
                assert d>0 and system*X==rhs*d
                compare_indices=others_i if by_columns else others_j
                for k in range(0,len(compare_indices),row_batch):
                    test=compare_indices[k:k+row_batch]
                    if by_columns:
                        left=sub(R,test,pivots)*X
                        right=sub(R,test,part)*d
                    else:
                        left=X.transpose()*sub(R,selected,test)
                        right=sub(R,part,test)*d
                    if left!=right:
                        accepted=False
                        break
                if not accepted:
                    break
            del inverse,system_q,system
        if not accepted:
            continue
        den=1
        for i in selected:
            den*=scales[i]
        det=fmpq(C.det(),den)
        assert det
        B=fmpq_mat(rank,nc,[M[i,j] for i in selected for j in range(nc)])
        return selected,pivots,B,det,nr*nc
    # No unverified rank and no dangerous dense-inverse fallback.
    raise ArithmeticError("All fixed modular proposals rejected by exact residuals")

def controls():
    rng=random.Random(20261215)
    p=PRIMES[0]
    tests=[fmpq_mat(0,3),fmpq_mat(4,0),fmpq_mat(3,5),
           fmpq_mat([[1,0,0],[0,p,0],[1,p,0]]),
           fmpq_mat([[fmpq(1,p),0],[0,fmpq(2,3)],[fmpq(1,p),fmpq(2,3)]])]
    for m,n,r in [(4,7,2),(8,3,2),(12,11,5),(3,9,3),(10,10,10),(14,6,4),(6,14,4)]:
        for _ in range(6):
            L=fmpq_mat([[fmpq(rng.randrange(-9,10),rng.randrange(1,12)) for j in range(r)] for i in range(m)])
            R=fmpq_mat([[fmpq(rng.randrange(-9,10),rng.randrange(1,12)) for j in range(n)] for i in range(r)])
            tests.append(L*R)
    checks=0
    for M in tests:
        s,j,B,d,n=blocked_rows(M,block=2,row_batch=3)
        os,oj,OB,od,on=previous.original_independent_rows(M)
        assert len(s)==len(os) and n==on
        assert B==fmpq_mat(len(s),M.ncols(),[M[i,k] for i in s for k in range(M.ncols())])
        if s:
            minor=fmpq_mat([[B[i,k] for k in j] for i in range(len(s))])
            assert minor.det()==d and d
            rhs=fmpq_mat([[M[i,k] for k in j] for i in range(M.nrows())])
            assert minor.transpose().solve(rhs.transpose()).transpose()*B==M
        else:
            assert M==fmpq_mat(M.nrows(),M.ncols())
        checks+=n
    try:
        blocked_rows(tests[3],(p,),block=1)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("exceptional proposal accepted")
    print(json.dumps(dict(blocked_controls=True,matrices=len(tests),exact_positions=checks,
                         exceptional_prime_rejected=True)),flush=True)

def main():
    start=monotonic_ns()
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","matrix","extra","full-review","work","output","recovery"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--label",required=True)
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
    manifest=json.loads(args.recovery.read_text())
    assert manifest["run_id"]==49439691891 and manifest["all_outputs"]==[list(x) for x in all_outputs]
    completed={tuple(v["output"]) for j in manifest["jobs"] for k in ("restored","native") for v in j[k]}
    missing={tuple(x) for x in manifest["missing"]}
    assert len(completed)==43 and len(missing)==29 and not completed&missing and completed|missing==set(all_outputs)
    chosen=tuple(map(int,args.label))
    assert chosen in missing and old.labelstr(chosen)==args.label
    args.work.mkdir(parents=True,exist_ok=False)
    args.output.mkdir(parents=True,exist_ok=False)
    old.independent_rows=blocked_rows
    counts=old.stage(args,inputs,routes,types,[chosen])
    rec=old.output_equations(args,chosen,routes,types,counts[chosen])
    (args.output/(args.label+".receipt.json")).write_text(json.dumps(rec,indent=2)+"\n")
    result=dict(passed=True,scope="Full raw output, before scalar transfer and matter",output=chosen,
                matrix_sha256=old.MATRIX,full_review_sha256=old.digest(args.full_review),
                equations_sha256=rec["equations_sha256"],source_sha256=old.digest(Path(__file__)),
                elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    (args.output/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(dict(padic_stats=LIFT_STATS)),flush=True)
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    main()
