"""Compile the exact native backend and preserve source/binary/toolchain pins."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import resource
import subprocess
import time

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--library',type=Path,required=True)
    parser.add_argument('--receipt',type=Path,required=True);args=parser.parse_args()
    if args.receipt.exists():raise ValueError('build receipts are immutable')
    source=HERE/'native_words.cpp';library=args.library.resolve()
    command=['g++','-O3','-std=c++17','-march=native','-shared','-fPIC',str(source),'-o',str(library)]
    wall=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN)
    version=subprocess.check_output(['g++','--version'],text=True)
    subprocess.run(command,check=True)
    children=resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu=time.process_time()+children.ru_utime+children.ru_stime-before.ru_utime-before.ru_stime
    receipt={'schema':'f4-native-build-v1','source_sha256':sha256(source.read_bytes()).hexdigest(),
             'binary_sha256':sha256(library.read_bytes()).hexdigest(),'command':command,
             'compiler_version':version,'machine':platform.machine(),'platform':platform.platform(),
             'cpu_seconds':cpu,'wall_seconds':time.monotonic()-wall,
             'peak_rss_bytes':max(children.ru_maxrss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)*1024,
             'exit_status':0,'time_scope':'CPU includes interpreter and compiler; wall starts before compiler version query.'}
    args.receipt.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))


if __name__=='__main__':main()
