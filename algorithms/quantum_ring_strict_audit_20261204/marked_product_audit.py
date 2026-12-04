"""Direct one-loop marked product on undifferentiated Sp trace polynomials.

Uses the existing Taylor letters and fundamental trace-dual metric.  The
integrand is the no-input-derivative specialization of manuscript eq-2-34.
This is an independent contraction implementation, not a Ward-equation solve.
Run only on the pinned public source tree supplied by certificate_audit.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product as choices
from pathlib import Path
import gzip
import hashlib
import json
import math
import pickle
import sys
import time

HERE = Path(__file__).resolve().parent
REPO = HERE / 'certificate_audit/repo'
for directory in sorted({str(p.parent) for p in REPO.rglob('*.py')}):
    sys.path.append(directory)

import mixed_incoming as m
from fortuity.full.letters import is_ferm
from product_replay import reconstruct, recipes, expand, trace_monomial
from sp3_omega_product_replay import trace_factor
from so7_hair_first import product
from trace_descent import action, settings


def clean(row):
    return {w:c for w,c in row.items() if c}


def sign_order(written, reference, parity):
    pos = {x:i for i,x in enumerate(reference)}
    odd = [pos[x] for x in written if parity[x]]
    return (-1)**sum(x>y for i,x in enumerate(odd) for y in odd[i+1:])


@lru_cache(None)
def theta_rule(left, right, a_parity):
    """Berezin coefficient in C (delta A/delta C) (delta B/delta C).

    Native C = sum theta^S Psi_S.  Eq-A-16 becomes
    delta/delta C = sum (-1)^|S| eps(S,S^c) theta^(S^c) d_left/dPsi_S.
    The output order of component coefficients is [C, A remainder, B remainder].
    """
    all_indices = (0,1,2)
    lc = tuple(i for i in all_indices if i not in left)
    rc = tuple(i for i in all_indices if i not in right)
    if set(lc) & set(rc):
        return 0, ()
    output = tuple(i for i in all_indices if i not in lc and i not in rc)
    p_output = (len(output)+1)%2
    p_left = (len(left)+1)%2
    theta = output+lc+rc
    exponent = (len(left)+len(right)
                +sum(x>y for x in left for y in lc)
                +sum(x>y for x in right for y in rc)
                +p_output*len(lc)
                +(p_output+a_parity-p_left)*len(rc)
                +sum(x>y for i,x in enumerate(theta) for y in theta[i+1:]))
    return (-1)**exponent, output


@lru_cache(maxsize=30000)
def marked_word(left, right):
    """Contract one letter from each input and differentiate every remaining A letter.

    Both Lie gradients use the Sp defining-trace projection
    (M-M^natural)/2.  The eight color terms are the two orientations of
    tr(C [projection(gradient A), projection(gradient B)]).
    All Grassmann signs are computed against explicit component order.
    """
    traces=left+right
    letters=[l for tr in traces for l in tr]
    assert all(l[0]==l[1]==0 for l in letters)
    necks=[]
    cursor=0
    for tr in traces:
        necks.append(tuple(range(cursor,cursor+len(tr))))
        cursor+=len(tr)
    cutoff=sum(map(len,left))
    parity={i:int(is_ferm(l)) for i,l in enumerate(letters)}
    aparity=sum(parity[i] for i in range(cutoff))%2
    out=Counter()
    for ta in range(len(left)):
        for ua,i in enumerate(necks[ta]):
            ca=necks[ta][ua+1:]+necks[ta][:ua]
            sa=(-1)**(parity[i]*sum(parity[k] for k in range(i)))
            for tb in range(len(left),len(traces)):
                for ub,j in enumerate(necks[tb]):
                    cf,theta=theta_rule(letters[i][2],letters[j][2],aparity)
                    if not cf:
                        continue
                    cb=necks[tb][ub+1:]+necks[tb][:ub]
                    sb=(-1)**(parity[j]*sum(parity[k] for k in range(cutoff,j)))
                    rest=[k for k in range(len(letters)) if k not in (i,j)]
                    reference=[-1]+rest
                    parity[-1]=(len(theta)+1)%2
                    untouched=[necks[t] for t in range(len(traces)) if t not in (ta,tb)]
                    for rev_a,rev_b,swap in choices((0,1),repeat=3):
                        a=ca[::-1] if rev_a else ca
                        b=cb[::-1] if rev_b else cb
                        scale=Fraction(cf*sa*sb*(-1)**(rev_a*(len(a)+1)+rev_b*(len(b)+1)+swap),4)
                        joined=(-1,)+((b+a) if swap else (a+b))
                        result=untouched+[joined]
                        written=[k for tr in result for k in tr]
                        scale*=sign_order(written,reference,parity)
                        for differentiated in range(cutoff):
                            if differentiated==i:
                                continue
                            for first,second,epsilon in [((1,0),(0,1),1),((0,1),(1,0),-1)]:
                                def new_letter(k):
                                    if k==-1:
                                        return first+(theta,)
                                    if k==differentiated:
                                        return second+(letters[k][2],)
                                    return letters[k]
                                new=tuple(tuple(new_letter(k) for k in tr) for tr in result)
                                sig,w=m.so_canon(new)
                                if sig:
                                    out[w]+=scale*epsilon*sig
    return tuple(clean(out).items())


def marked(left,right):
    out=Counter()
    for w,n in left.items():
        for v,c in right.items():
            for z,a in marked_word(w,v):
                out[z]+=n*c*a
    return clean(out)


def recipe_rows(receipt):
    root=REPO/'algorithms/dual_singlets_20261118/taylor_hooks/bmn_633'
    chosen=recipes(json.loads(gzip.decompress((root/'product_recipe.json.gz').read_bytes())))
    base=json.loads(gzip.decompress((root/'products.json.gz').read_bytes()))
    reference=list(map(recipes,base['highest_weight_recipes']))
    combined=Counter(dict(chosen))
    for i,c in receipt['subtracted_recipes']:
        for factors,n in reference[i]:
            combined[factors]-=Fraction(c)*n
    return [(w,c) for w,c in sorted(combined.items()) if c]


@lru_cache(maxsize=10000)
def completed_monomial(factors):
    if not factors:
        return {():1},{}
    left,correction=completed_monomial(factors[:-1])
    right=trace_factor(factors[-1])
    classical=product(left,right)
    first=Counter(product(correction,right))
    first.update(marked(left,right))
    return classical,clean(first)


def main():
    settings()
    before=time.monotonic()
    p0,reconstruction=reconstruct()
    rows=recipe_rows(reconstruction)
    assert expand(rows,trace_monomial)==p0
    factors=sorted({g for w,c in rows for g in w})
    factor_rows=[]
    for i,g in enumerate(factors):
        factor=trace_factor(g)
        q0=m.q(factor)
        q1=action(factor,1,6,'Sp')
        assert not q0 and not q1,(g,len(q0),len(q1))
        factor_rows.append({'factor':g,'terms':len(factor),'Q0_terms':0,'Q1_terms':0})
    print('Literal protected factors checked',len(factors),flush=True)
    (HERE/'graviton_factor_receipt.json').write_text(json.dumps({
        'field':'Q','gauge':'Sp(3) = USp(6)','factors':len(factors),
        'quantum_action':'original native Q1, normalization unchanged',
        'literal_Q0_and_Q1_zero_for_every_factor':True,'rows':factor_rows,
        'elapsed_seconds':time.monotonic()-before},indent=2)+'\n')
    # Paper's quadratic graviton example, in existing Taylor components.
    a=trace_factor((0,0,2,0,0,0,0,0))
    b=trace_factor((0,0,0,2,0,0,0,4))
    ab=product(a,b)
    correction=marked(a,b)
    qa=action(ab,1,6,'Sp')
    qc=m.q(correction)
    ratios={-Fraction(qa.get(w,0))/c for w,c in qc.items() if c}
    print('Quadratic control:',len(ab),len(correction),len(qa),len(qc),'ratios',ratios,flush=True)
    assert qc=={w:-c for w,c in qa.items()},'Direct contraction convention failed control'
    control={'product_terms':len(ab),'marked_correction_terms':len(correction),
        'Q1_product_terms':len(qa),'Q0_correction_terms':len(qc),
        'exact_Ward_residual_terms':0,'required_rescaling':'1; no rescaling performed'}
    p1=Counter()
    for i,(factors,n) in enumerate(rows):
        classical,correction=completed_monomial(factors)
        for w,c in correction.items():
            p1[w]+=n*c
        if i%100==0:
            print('Direct marked products',i,'/',len(rows),flush=True)
    p1=clean(p1)
    q1p0=action(p0,1,6,'Sp')
    q0p1=m.q(p1)
    residual=Counter(q0p1)
    residual.update(q1p0)
    residual=clean(residual)
    assert not residual,(len(residual),'Direct marked Ward residual')
    with (HERE/'direct_marked_rows.pkl').open('wb') as out:
        pickle.dump({'P0':p0,'P1_marked':p1,'Q1P0':q1p0},out)
    exported={'coefficient_field':'Q',
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'group':'Sp(3) = USp(6)',
        'polynomials':{key:[[w,str(c)] for w,c in sorted(row.items())]
            for key,row in {'P0':p0,'P1_marked':p1,'Q1P0':q1p0}.items()}}
    raw=json.dumps(exported,separators=(',',':')).encode()+b'\n'
    compressed=gzip.compress(raw,mtime=0)
    (HERE/'direct_marked_polynomials.json.gz').write_bytes(compressed)
    receipt={'field':'Q','group':'Sp(3) = USp(6)',
        'source_equation':'main.tex eq-2-34, no input holomorphic derivatives',
        'evaluation':'direct Berezin/component/color contractions; no Ward solve',
        'protected_factors':len(factor_rows),'graviton_monomials':len(rows),
        'P0_terms':len(p0),'P1_marked_terms':len(p1),
        'Q1P0_terms':len(q1p0),'Q0P1_marked_terms':len(q0p1),
        'full_formal_Ward_residual_terms':len(residual),
        'P1_marked_denominator':math.lcm(*(Fraction(c).denominator for c in p1.values())),
        'export_sha256':hashlib.sha256(compressed).hexdigest(),
        'export_bytes':len(compressed),
        'quadratic_manuscript_control':control,
        'elapsed_seconds':time.monotonic()-before}
    (HERE/'direct_marked_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':
    main()
