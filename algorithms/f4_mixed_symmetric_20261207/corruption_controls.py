"""Reject changed seeds, missing mixed coordinates, changed kernels and Weyl signs."""
import argparse
from collections import defaultdict
from copy import deepcopy
from hashlib import sha256
from itertools import combinations_with_replacement
import gzip
import json
from pathlib import Path

from review import Native, Q, mixed_review, review_seeds


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,default=Path(__file__).resolve().parents[2])
    for name in ('native','packet'):
        p.add_argument('--'+name,type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path)
    mode.add_argument('--verify',type=Path)
    args=p.parse_args()
    raw=args.packet.read_bytes()
    packet=json.loads(gzip.decompress(raw) if args.packet.suffix=='.gz' else raw)
    native=Native(args.repository,args.native,packet)
    by_weight=defaultdict(list)
    for monomial in combinations_with_replacement(range(26),packet['degree']):
        weight=tuple(sum(native.small_weights[i][j] for i in monomial) for j in range(4))
        by_weight[weight].append(monomial)
    controls=[]
    def expect(name,changed,operation):
        try:
            operation(changed)
        except (ArithmeticError,ValueError) as error:
            controls.append(dict(name=name,rejected=True,error_type=type(error).__name__,message=str(error)))
        else:
            raise ArithmeticError('Accepted corrupted packet: '+name)
    changed=deepcopy(packet)
    changed['columns'][0]['seed'][0][-1]*=2
    expect('changed_extremal_seed',changed,lambda d:review_seeds(native,d,by_weight))
    changed=deepcopy(packet)
    changed['rows'].pop(0)
    expect('missing_required_mixed_row',changed,lambda d:mixed_review(native,d,by_weight))
    changed=deepcopy(packet)
    changed['types'][0]['rational_kernel'][0][0]+=1
    expect('changed_rational_kernel',changed,lambda d:mixed_review(native,d,by_weight))
    changed=deepcopy(packet)
    for row in changed['mirror']:
        row[2]=str(-Q(row[2]))
    expect('wrong_longest_Weyl_cubic_sign',changed,lambda d:Native(args.repository,args.native,d))
    result=dict(schema='f4-symmetric26-review-corruption-controls-v1',packet_sha256=sha256(raw).hexdigest(),
                reviewer_sha256=sha256(Path(__file__).with_name('review.py').read_bytes()).hexdigest(),
                control_driver_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                attribution={'kind':'internal AI review','agent_task':'score_audit'},
                controls=controls,accepted=len(controls)==4)
    encoded=(json.dumps(result,indent=2)+'\n').encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes()!=encoded:
        raise ArithmeticError('The deterministic corruption-control receipt differs')
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    main()
