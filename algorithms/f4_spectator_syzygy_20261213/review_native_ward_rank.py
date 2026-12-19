"""Independent lower-rank proof for the complete native Ward presentations.
Regenerate and hash every literal row, independently compute a modular rank
with integer C++ (opposite pivot tie-breaks), and compare with the exact
character kernel count. No projected frame or new differential claim.
"""
import argparse, hashlib, json, random, subprocess, tempfile
from pathlib import Path
from fractions import Fraction as F
import sys
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
P=1000037
PINS={
"0006":(655728,1553204,655647,81,2293386,"67b67cccd8c78305c1ccaec225c7630bace21aaaaba3efb8434275df3cd0e1ff"),
"2004":(291599,602546,291348,251,987329,"af31a60257e193520ac9641a479fa2a0c87c328054f436e22191ad92cfc0bcdc"),
"0015":(142379,315401,142287,92,483850,"e209e9a8de42591ec7d7c0a33cf1448ad6145f0af47d1826a44e24244db348a4"),
"1014":(93751,190148,93564,187,312444,"9af20e53eb17f7abf34f3b48a576bfb921b6aecf969ff3f2a86853713c3a1931"),
"0024":(18384,37107,18328,56,57674,"c2ae8500bf1b0812d238f3dfa6dadddb180fc31a876252779999d50392c8b9e7"),
}
def write_row(f,row):
    pairs=[(j,x.numerator*pow(x.denominator,-1,P)%P) for j,x in sorted(row.items()) if x]
    pairs=[(j,x) for j,x in pairs if x]
    f.write(str(len(pairs))+" "+" ".join(f"{j} {x}" for j,x in pairs)+"\n")
def control(exe):
    rng=random.Random(16122026);checks=0;nontrivial=0
    for n in range(1,31):
        for j in range(16):
            m=rng.randint(1,35)
            A=[[rng.randint(-3,3) if rng.random()<.25 else 0 for k in range(n)] for i in range(m)]
            B=[list(map(F,r)) for r in A];rank=0
            for k in range(n):
                i=next((i for i in range(rank,m) if B[i][k]),None)
                if i is None:continue
                B[i],B[rank]=B[rank],B[i];u=B[rank][k];B[rank]=[x/u for x in B[rank]]
                for i in range(rank+1,m):
                    u=B[i][k]
                    if u:B[i]=[x-u*y for x,y in zip(B[i],B[rank])]
                rank+=1
            import io
            s=io.StringIO();s.write(f"{m} {n} {P}\n")
            for row in A:write_row(s,{k:F(x) for k,x in enumerate(row) if x})
            got,ops,peak=map(int,subprocess.check_output([str(exe)],input=s.getvalue(),text=True).split())
            assert got==rank;checks+=1;nontrivial+=ops>0
    assert checks==480 and nontrivial==418
    return {"exact_rational_dense_rank_controls":checks,"nontrivial_elimination_controls":nontrivial}
def native(exe,label):
    import ACTUAL_TYPE_MATTER as m
    import matter_rhs_ward as w
    n,nr,r,k,nm,expected=PINS[label]
    t=tuple(-int(x) for x in label)
    basis=w.standard(m,t);ix={q:i for i,q in enumerate(basis)}
    assert len(basis)==len(ix)==n
    assert sum(1 for _ in m.all_matter(t))==nm
    chars=json.loads((HERE/"matter-ward-character-control.json").read_text())
    ch=next(x for x in chars["records"] if x["type"]==label)
    assert (ch["standard"],sum(ch["ward_predecessors"]),ch["free"],ch["ordered"])==(n,nr,k,nm)
    h=hashlib.sha256();count=0;counts=[];nonzero=0
    child=subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    with child.stdin as f:
        f.write(f"{nr} {n} {P}\n")
        for e in m.data["raising"]:
            pred=w.standard(m,m.minus(t,m.weights[e]));counts.append(len(pred))
            assert len(set(pred))==len(pred)
            for q in pred:
                z={ix[u]:F(str(v)) for u,v in w.action_row(m,q,e).items() if v}
                h.update((json.dumps([[j,str(v)] for j,v in sorted(z.items())],separators=(",",":"))+"\n").encode())
                write_row(f,z);count+=1;nonzero+=len(z)
    with child.stdout as f:
        rank,updates,peak=map(int,f.read().split())
    assert child.wait()==0
    assert count==nr and sorted(counts)==sorted(ch["ward_predecessors"])
    assert h.hexdigest()==expected
    assert rank==r==n-k
    return {"label":label,"all_original_rows":nr,"native_columns":n,"exact_row_digest":expected,
            "original_nonzero_coefficients":nonzero,"modular_prime":P,"independent_modular_rank":rank,
            "character_upper_bound":n-k,"exact_rank":rank,"homogeneous_dimension":k,
            "original_ordered_matter_rows":nm,"modular_row_updates":updates,"max_active_row_support":peak,
            "shared_inputs":"same native row generator and independent complete character count; separate integer elimination",
            "score_credit":0}
def main():
    p=argparse.ArgumentParser();p.add_argument("--label",choices=PINS);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"rank"
        subprocess.run(["g++","-std=c++17","-O2",str(HERE/"ward_incidence_rank.cpp"),"-o",str(exe)],check=True)
        result=control(exe)
        if a.label:result.update(native(exe,a.label))
    a.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)
if __name__=="__main__":main()
