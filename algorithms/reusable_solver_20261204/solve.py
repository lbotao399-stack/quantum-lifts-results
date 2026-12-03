"""One group/charge/output entry point for the frozen complete panel tasks."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group',required=True,choices=['SU3','Sp3','SO11'])
    parser.add_argument('--charges',required=True,help='Native dotted-first five-integer tuple as JSON.')
    parser.add_argument('--output',required=True,choices=['primitive_generator','fortuitous_quotient','third_differential'])
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--sources',type=Path)
    args=parser.parse_args();charges=json.loads(args.charges)
    assert isinstance(charges,list) and len(charges)==5 and all(type(x)is int and x>=0 for x in charges)
    if (args.group,charges,args.output)==('SU3',[4,4,3,0,0],'primitive_generator'):
        from su3_task import run
        result=run(args.work,args.sources)
    elif (args.group,charges,args.output)==('Sp3',[3,3,5,0,0],'fortuitous_quotient'):
        root=Path(__file__).resolve().parents[2]
        subprocess.run([sys.executable,'-u','-B',str(root/'algorithms/autonomous_sp3_20261204/run.py'),
                        '--repo',str(root),'--work',str(args.work),'--group',args.group,
                        '--charges',json.dumps(charges),'--output',args.output],check=True)
        result=json.loads((args.work/'result.json').read_text())
    elif (args.group,charges,args.output)==('SO11',[6,6,0,0,0],'third_differential'):
        root=Path(__file__).resolve().parents[2]
        sys.path.insert(0,str(root/'algorithms/orthogonal_extremal_first_20261203'))
        from so11_task import run
        result=run(args.work,args.sources or root,charges=tuple(charges))
    else:
        raise SystemExit('The other native task adapters are not complete yet; no partial result is certified.')
    print(json.dumps({k:v for k,v in result.items() if k in ['passed','group','requested_output','summary','wall_seconds']}),flush=True)


if __name__=='__main__':main()
