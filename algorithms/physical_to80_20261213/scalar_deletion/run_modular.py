"""Execute complete simultaneous maps on a chosen prefix of the fixed prime list."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from time import monotonic

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--work',type=Path,required=True)
parser.add_argument('--count',type=int,required=True)
args=parser.parse_args()
primes=json.loads((args.work/'primes.json').read_text())[:args.count]
layout=json.loads((args.work/'coordinate-layout.json').read_text())
assert len(layout['records'])==53
expected={'_'.join(map(str,row['weight']))+'.txt' for row in layout['records']}
for prime in primes:
    folder=args.work/('map'+str(prime));resource=args.work/('map-resource'+str(prime)+'.json')
    if folder.exists() and {p.name for p in folder.glob('*.txt')}==expected:
        if not resource.exists():
            resource.write_text(json.dumps({'prime':prime,'status':'Existing complete first invocation; no additional timing claim.'})+'\n')
        continue
    started=monotonic()
    with (args.work/('map-mod'+str(prime)+'.log')).open('w') as out:
        child=subprocess.Popen([str(args.work/'simultaneous'),str(prime),'0','52',folder.name],
                               cwd=args.work,stdout=out,stderr=subprocess.STDOUT)
        pid,status,usage=os.wait4(child.pid,0);assert pid==child.pid
        child.returncode=os.waitstatus_to_exitcode(status)
    record={'prime':prime,'exit_code':child.returncode,'wall_seconds':monotonic()-started,
            'user_seconds':usage.ru_utime,'system_seconds':usage.ru_stime,'rss_kib':usage.ru_maxrss,
            'affinity':sorted(os.sched_getaffinity(0)),
            'inputs':{name:sha256((args.work/name).read_bytes()).hexdigest()
                      for name in ('colour.dat','casimir.dat','source-rational.dat','target-rational.dat','couplings.dat','frame.dat')}}
    resource.write_text(json.dumps(record,indent=2)+'\n')
    assert child.returncode==0,prime
    assert {p.name for p in folder.glob('*.txt')}==expected
    print(json.dumps({'prime':prime,'complete_types':53,'cpu_seconds':usage.ru_utime+usage.ru_stime}),flush=True)
