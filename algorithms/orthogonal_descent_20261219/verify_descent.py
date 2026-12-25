"""Reconstruct all results and compare immutable scientific inputs."""
from hashlib import sha256
from pathlib import Path
import json
import sys

import first_image
import congruences
import moments
import audit

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
EARLY = ALG/'higher_lifts_20261211'
OLD = ALG/'orthogonal_extremal_first_20261203/native_inputs'
WORK = ALG/'su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work'


def verify():
    r = first_image.reduced()
    assert r==json.loads((HERE/'first_image.json').read_bytes())
    congruences.check()
    calc = moments.run()
    assert calc==json.loads((HERE/'moments.json').read_bytes())
    native = audit.check()
    files = [HERE/name for name in ('first_image.py','congruences.py','moments.py','audit.py',
                                    'verify_descent.py','first_image.json','moments.json')]
    files += [EARLY/('so19-'+name) for name in ('complete-relation-image.json.gz',
              'flavour-frame-efficient.json.gz','first-three-coordinates.json','next-six-coordinates.json')]
    files += [OLD/name for name in ('orthogonal_odd_trace_primitive.py','orthogonal_glueball_first_pair.py',
                                    'orthogonal_glueball_second_sources.py','rank_four_lowered_replay.py')]
    files += [WORK/'so8-protected/q1d_exact.py',WORK/'so8-bmn/vendor/fortuity/full/q1.py',
              WORK/'so8-bmn/vendor/fortuity/full/letters.py']
    return dict(native=native,sha256={str(p.relative_to(ALG.parent)):sha256(p.read_bytes()).hexdigest()
                                     for p in files})


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    path = HERE/'verification.json'
    data = json.dumps(verify(),indent=2,sort_keys=True)+'\n'
    if sys.argv[1:]==['--write']:
        path.write_text(data)
    else:
        assert path.read_text()==data
    print('Verified full ordered first image, congruences and corrected third pairing.')
