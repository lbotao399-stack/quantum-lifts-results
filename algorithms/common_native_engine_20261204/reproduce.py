#!/usr/bin/env python3
"""Fresh native reconstruction of the three registered common imports."""
from pathlib import Path
import argparse,json,os,subprocess,sys,time

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]

def main():
    parser=argparse.ArgumentParser();parser.add_argument('work',type=Path);a=parser.parse_args()
    a.work.mkdir(parents=True,exist_ok=True);assert not any(a.work.iterdir()),'Use an empty work directory.'
    records=[];start=time.monotonic()
    def run(script,*args):
        begin=time.monotonic();cmd=[sys.executable,'-B',str(script),*map(str,args)]
        subprocess.run(cmd,check=True,cwd=ROOT,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
        records.append(dict(script=str(Path(script).relative_to(ROOT)),exit_code=0,seconds=time.monotonic()-begin))
    run(ROOT/'algorithms/su3_generator_20261124/assemble_artifacts.py')
    for group in ['SU3','SO7','G2']:run(HERE/'engine.py','--group',group)
    run(HERE/'independent_review.py')
    run(ROOT/'algorithms/fortuitous_duals_20261123/so11/reproduce.py','--repo',ROOT,'--work',a.work/'so11')
    run(ROOT/'algorithms/su3_generator_20261124/reproduce.py',a.work/'su3','--receipt',a.work/'su3-receipt.json')
    run(HERE/'independent_so11_frames.py','--work',a.work/'so11')
    run(HERE/'independent_su3_frames.py','--certificate',a.work/'su3/certificate')
    run(HERE/'import_g2.py')
    run(HERE/'independent_g2_import.py')
    run(HERE/'adapters.py','SO11','--work',a.work/'so11')
    run(HERE/'adapters.py','SU3','--work',a.work/'su3/certificate','--receipt',a.work/'su3-receipt.json')
    run(HERE/'adapters.py','G2')
    run(HERE/'verify_common.py','--self-test')
    result=dict(passed=True,stages=records,seconds=time.monotonic()-start)
    (a.work/'reproduction-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
