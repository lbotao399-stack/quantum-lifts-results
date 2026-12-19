"""Rebuild the trace-identity and survival-bound checks."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import sys

import upper
import check_resolvent
import check_cuts

HERE = Path(__file__).resolve().parent


def run():
    check_resolvent.pauli()
    check_resolvent.pair()
    native = check_cuts.check()
    cases = [upper.result(N,N//2+1) for N in range(9,35)]
    for row in cases:
        check_resolvent.independent_rows(row)
    old = json.loads((HERE/'moments.json').read_text())
    for N,p,x in old['controls']:
        # Here d=2p-N need not be 1 or 2. Reproduce each original
        # closed-form third differential with no spectator rescaling.
        row = upper.result(N,p)
        assert row['order_bound']==3 and F(row['coefficient_for_unit_leading_row'])==F(x)
    r4,r5 = cases[19-9]['matrix'][:2]
    t = r5[2]
    # The normalized R5-t*R4 coefficient in the remaining grade two.
    # C2 is the six-marker extraction with a^5. The three distinct
    # bilinears give -12 times (-1/2)^3, with factor 1/4 and norm D2.
    c2 = F(-12,4*upper.norm(2))*F(-1,2)**3
    d3 = -(r5[1]-t*r4[1])*c2 / upper.scale(10,5)
    assert d3==F(old['d3'])
    paths = ['upper.py','verify_upper.py','check_cuts.py','check_resolvent.py','audit.py',
             'moments.json','verification.json','RESOLVENT.md','FIRST_INVISIBLE.md']
    return dict(cases=cases,native=native,third_controls=len(old['controls']),
                third_pairing=str(d3),sha256={p:sha256((HERE/p).read_bytes()).hexdigest() for p in paths})


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    path = HERE/'upper.json'
    data = json.dumps(run(),indent=2,sort_keys=True)+'\n'
    if sys.argv[1:]==['--write']:
        path.write_text(data)
    else:
        assert path.read_text()==data
    print('Verified the trace rules, paired resolvents, factorials and 26 upper bounds.')
