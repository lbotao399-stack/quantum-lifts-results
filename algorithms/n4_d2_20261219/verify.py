"""Recompute every certificate and compare source and output hashes."""
from hashlib import sha256
from pathlib import Path
import json
import sys

import check_ward
import chain
import check_chain


def receipt():
    here = Path(__file__).resolve().parent
    root = here.parents[1]
    work = check_ward.RUNTIME
    names = [here/name for name in ('chain.py','chain.json','line.py','check_ward.py',
                                    'check_chain.py','verify.py')]
    names.extend(check_ward.DATA/name for name in ('reverse-ward-nine.json','ward-separation-degree12.json'))
    names.extend(check_ward.FAN/name for name in ('fan_action.py','fan_moments.py'))
    names.extend(work/'so8-protected'/name for name in ('q1d_exact.py','q2d_exact.py'))
    names.extend(work/'so8-bmn/vendor/fortuity/full'/name for name in
                 ('q1.py','letters.py','words.py','wordenum.py'))
    names.extend([work/'upstream/q2bmn.py',work.parents[1]/'sp3-native.nosync/su_trace_adapter_v1.py'])
    data = chain.run()
    assert (here/'chain.json').read_text()==json.dumps(data,sort_keys=True,separators=(',',':'))+'\n'
    return dict(sha256={str(p.relative_to(root)):sha256(p.read_bytes()).hexdigest() for p in names},
                chain=check_chain.check(),packets=check_ward.check_packets(),
                symbols=check_ward.check_symbols(),brackets=check_ward.run([1,2,3,4,5]))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    output = json.dumps(receipt(),indent=2,sort_keys=True)+'\n'
    path = Path(__file__).resolve().with_name('receipt.json')
    if sys.argv[1:]==['--write']:
        path.write_text(output)
    else:
        assert path.read_text()==output
    print('Verified exact trace chain, direct coefficients, line tables and Ward checks')
