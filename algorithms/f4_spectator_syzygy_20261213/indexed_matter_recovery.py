"""Run the indexed exact evaluator against unchanged native input/control drivers."""
from pathlib import Path
import os
import sys
import subprocess
import ACTUAL_TYPE_MATTER as m
import matter_rhs_factor_routes as f
import ward_sparse_native as w
import recover_sparse_routed_matter as recover

def main():
    sys.set_int_max_str_digits(0)
    original=m.run
    count=0
    def run(*args,**kwargs):
        nonlocal count
        args=list(args)
        for i,a in enumerate(args):
            if str(a).endswith('/matter_factor_evaluator_routes.cpp'):
                assert args[0]=='g++'
                args[i]=m.HERE/'matter_factor_evaluator_indexed.cpp'
                count+=1
        return original(*args,**kwargs)
    m.run=run
    mode=sys.argv.pop(1)
    if mode=='control':
        assert len(sys.argv)==4
        packet,archive,work=map(Path,sys.argv[1:])
        w.install(m)
        f.control(packet,archive,work,'0008')
        subprocess.run(['./eval-old','--indexed-metric-control'],check=True)
    elif mode=='recover':
        recover.main()
    else:
        raise ValueError(mode)
    assert count==1, count
if __name__=='__main__':
    main()
