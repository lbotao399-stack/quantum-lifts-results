"""Verify universal active-trace polynomial identities before marker projection.

These identities do not depend on the odd scalar-marker order.  Their
factorial spectator extraction therefore proves the mixed and five-scalar
terms uniformly, not by fitting finitely many marker orders.
"""
from collections import Counter
from pathlib import Path
import argparse
import json
import time
import verify as native


def run():
    started=time.monotonic()
    determinant=native.trace_polynomial((0,1,2))
    local=native.local_coordinates(7)
    ghost=native.ghost_spectators(1)
    single={key:c for key,c in ghost.items() if key[1]==0}
    mixed=Counter()
    for active,pairs,coefficient in local:
        if len(pairs)==2 and all(pair==(native.MINUS,native.PLUS)for pair in pairs):
            for key,c in native.trace_polynomial(active).items():mixed[key]+=coefficient*c
    mixed={key:c for key,c in mixed.items()if c}
    predicted=Counter()
    for (mask,degree,doubles),coefficient in determinant.items():
        assert mask==doubles==0
        for (other,used),c in single.items():
            predicted[other,degree,used]+=4*coefficient*c
        predicted[0,degree,1]-=6*coefficient
    predicted={key:c for key,c in predicted.items()if c}
    assert mixed==predicted
    scalar_rows=[]
    for flavour in native.PHI:
        actual=Counter()
        for active,pairs,coefficient in local:
            if pairs==((native.MINUS,native.PLUS),(flavour,flavour)):
                for key,c in native.trace_polynomial(active).items():actual[key]+=coefficient*c
        actual={key:c for key,c in actual.items()if c}
        _,bilinear=native.canonical_trace((flavour,flavour))
        expected=Counter()
        for (mask,degree,doubles),coefficient in determinant.items():
            for (other,scalar,used),c in native.trace_polynomial(bilinear).items():
                assert not(mask or doubles or other or used)
                expected[0,tuple(x+y for x,y in zip(degree,scalar)),0]+=4*coefficient*c
        expected={key:c for key,c in expected.items()if c}
        assert actual==expected
        scalar_rows.append({'flavour':flavour,'polynomial_coefficients':[[key,str(c)]for key,c in sorted(actual.items())],
                            'identity':'weighted five-scalar polynomial =4*det(X)*original scalar-bilinear log-Pfaffian polynomial'})
    return {'complete_mixed_polynomial_coefficients':[[key,str(c)]for key,c in sorted(mixed.items())],
            'ghost_bilinear_polynomial':[[key,str(c)]for key,c in sorted(ghost.items())],
            'mixed_identity':'weighted mixed active polynomial =det(X)*(4*single-ghost bilinear -6*double-path marker)',
            'uniform_mixed_extraction':'For q=p-r-3, the relative single-marker term is4*3=12 and the double-path term is(-6)/(-2)*q=3q. The native common orientation gives-12-3q=-3(p-r+1).',
            'five_scalar_identities':scalar_rows,
            'uniform_five_scalar_extraction':'For m=(r-1)/2, each of three flavours gives4*m before the native common orientation, hence-12*m=-6(r-1).',
            'scope':'Exact full coefficient-polynomial identities before applying det(partial)^r, valid for every marker order with the stated scalar/ghost spectator counts.',
            'wall_seconds':time.monotonic()-started,'passed':True}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();result=run()
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print('Exact mixed and all three five-scalar polynomial identities passed.',flush=True)
